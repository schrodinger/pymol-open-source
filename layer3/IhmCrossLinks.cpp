#include "IhmCrossLinks.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "AtomInfo.h"
#include "CifFile.h"
#include "CoordSet.h"
#include "Executive.h"
#include "Lex.h"
#include "ObjectDist.h"
#include "ObjectMolecule.h"
#include "Property.h"
#include "Scene.h"
#include "Setting.h"

namespace
{

constexpr const char* SATISFIED_COLOR = "tv_blue";
constexpr const char* VIOLATED_COLOR = "tv_red";

/// A `_ihm_cross_link_restraint` row
struct Restraint {
  std::string group_id; ///< Rows sharing it are ambiguous
  std::array<std::string, 2> asym_ids;
  std::array<int, 2> seq_ids{};        ///< Label numbering
  std::array<std::string, 2> atom_ids; ///< Empty unless by-atom
  double threshold = 0.0;
  bool lower_bound = false; ///< Harmonic restraints count as upper bounds
  bool any = false;         ///< Conditional ANY: one row of the group suffices
  bool by_feature = false;  ///< Measured between bead surfaces

  /**
   * @param distance Center distance of the ends
   * @param radii Sum of the bead radii of both ends, 0 for atoms
   * @return How far the ends are from satisfying it, <= 0 if they do
   */
  double excess(double distance, double radii) const
  {
    if (by_feature) {
      distance = std::max(0.0, distance - radii);
    }
    return lower_bound ? threshold - distance : distance - threshold;
  }
};

/// The candidate atoms of both ends of a restraint
struct Ends {
  const Restraint* restraint;
  std::array<std::vector<int>, 2> atoms;
};

/// A measured restraint of one state
struct Link {
  int atm1, atm2;
  bool satisfied;
};

bool iequals(std::string_view a, std::string_view b)
{
  return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](char x, char y) {
    return std::tolower(static_cast<unsigned char>(x)) ==
           std::tolower(static_cast<unsigned char>(y));
  });
}

/// True for '.', '?' and empty values (BinaryCIF reads those as empty)
bool missing(const pymol::cif_array* arr, unsigned i)
{
  return !arr->as_s(i)[0];
}

/// BinaryCIF is a MessagePack map, text CIF starts with text
bool is_bcif(std::string_view contents)
{
  if (contents.empty()) {
    return false;
  }
  const auto c = static_cast<unsigned char>(contents[0]);
  return (c & 0xf0) == 0x80 || c == 0xde || c == 0xdf;
}

std::vector<std::string> split_ids(std::string_view ids)
{
  std::vector<std::string> result(1);
  for (const char c : ids) {
    if (std::isspace(static_cast<unsigned char>(c)) || c == ',' || c == '+') {
      if (!result.back().empty()) {
        result.emplace_back();
      }
    } else {
      result.back() += c;
    }
  }
  if (result.back().empty()) {
    result.pop_back();
  }
  return result;
}

/**
 * @param pseudo_sites Incremented by the skipped restraints to pseudo sites
 * @return Restraints with label residues and a threshold
 */
std::vector<Restraint> read_restraints(
    const pymol::cif_data& block, int& pseudo_sites)
{
  std::vector<Restraint> restraints;
  const auto* ids = block.get_arr("_ihm_cross_link_restraint.id");
  if (!ids) {
    return restraints;
  }
  auto col = [&](const char* item) {
    return block.get_opt(
        ("_ihm_cross_link_restraint." + std::string(item)).c_str());
  };
  const auto *group = col("group_id"), *type = col("restraint_type"),
             *conditional = col("conditional_crosslink_flag"),
             *granularity = col("model_granularity"),
             *threshold = col("distance_threshold"),
             *pseudo = col("pseudo_site_flag");
  const std::array asym = {col("asym_id_1"), col("asym_id_2")};
  const std::array seq = {col("seq_id_1"), col("seq_id_2")};
  const std::array atom = {col("atom_id_1"), col("atom_id_2")};

  for (unsigned i = 0, n = ids->size(); i < n; ++i) {
    if (missing(seq[0], i) || missing(seq[1], i) || missing(threshold, i)) {
      continue;
    }
    if (iequals(pseudo->as_s(i), "YES")) {
      ++pseudo_sites;
      continue;
    }
    Restraint& r = restraints.emplace_back();
    r.group_id = missing(group, i) ? ids->as_s(i) : group->as_s(i);
    for (int end = 0; end < 2; ++end) {
      r.asym_ids[end] = asym[end]->as_s(i);
      r.seq_ids[end] = seq[end]->as_i(i);
      r.atom_ids[end] = atom[end]->as_s(i);
    }
    r.threshold = threshold->as_d(i);
    r.lower_bound = iequals(type->as_s(i), "lower bound");
    r.any = iequals(conditional->as_s(i), "ANY");
    r.by_feature = iequals(granularity->as_s(i), "by-feature");
  }
  return restraints;
}

/// Label residue range of a bead (#998 convention), none for atoms
std::optional<std::pair<int, int>> bead_range(
    PyMOLGlobals* G, const AtomInfoType& ai)
{
  if (ai.prop_id) {
    char begin[64], end[64];
    const char* b = PropertyGetAsString(G, ai.prop_id, "seq_id_begin", begin);
    const char* e = PropertyGetAsString(G, ai.prop_id, "seq_id_end", end);
    if (b && e) {
      return std::pair{std::atoi(b), std::atoi(e)};
    }
  }
  return std::nullopt;
}

/// Atoms and beads of a molecular object by label residue
class Residues
{
  PyMOLGlobals* m_G;
  const ObjectMolecule& m_obj;
  /// (asym_id, resv, inscode) -> atoms in index order
  std::map<std::tuple<std::string, int, char>, std::vector<int>> m_atoms;
  /// (asym_id, label seq_id) -> covering beads, smallest first
  std::map<std::pair<std::string, int>, std::vector<int>> m_beads;
  /// (asym_id, label seq_id) -> author resv and inscode of atomic residues
  std::map<std::pair<std::string, int>, std::pair<int, char>> m_auth;

public:
  /// Bead radius by atom index
  std::unordered_map<int, double> radius;

  Residues(PyMOLGlobals* G, const ObjectMolecule& obj)
      : m_G(G)
      , m_obj(obj)
  {
    // (span, atom, asym_id, first residue)
    std::vector<std::tuple<int, int, std::string, int>> beads;
    for (int atm = 0; atm < obj.NAtom; ++atm) {
      const auto& ai = obj.AtomInfo[atm];
      std::string asym_id = LexStr(G, ai.segi);
      if (auto range = bead_range(G, ai)) {
        beads.emplace_back(range->second - range->first, atm,
            std::move(asym_id), range->first);
        radius[atm] = ai.vdw;
      } else {
        m_atoms[{std::move(asym_id), ai.resv, ai.inscode}].push_back(atm);
      }
    }
    std::sort(beads.begin(), beads.end());
    for (const auto& [span, atm, asym_id, begin] : beads) {
      for (int seq_id = begin; seq_id <= begin + span; ++seq_id) {
        m_beads[{asym_id, seq_id}].push_back(atm);
      }
    }
  }

  bool has_atoms() const { return !m_atoms.empty(); }

  /// Map label to author numbering for atomic residues (cif_use_auth)
  void read_auth_numbering(const pymol::cif_data& block)
  {
    const auto* asym = block.get_opt("_pdbx_poly_seq_scheme.asym_id");
    const auto* seq = block.get_opt("_pdbx_poly_seq_scheme.seq_id");
    const auto* num = block.get_opt("_pdbx_poly_seq_scheme.pdb_seq_num");
    const auto* auth = block.get_opt("_pdbx_poly_seq_scheme.auth_seq_num");
    const auto* ins = block.get_opt("_pdbx_poly_seq_scheme.pdb_ins_code");
    for (unsigned i = 0, n = asym->size(); i < n; ++i) {
      const auto* resv = missing(num, i) ? auth : num;
      if (missing(seq, i) || missing(resv, i)) {
        continue;
      }
      m_auth[{asym->as_s(i), seq->as_i(i)}] = {
          resv->as_i(i), makeInscode(ins->as_s(i)[0])};
    }
  }

  /**
   * @return Atoms that may represent a cross-link end, best first: the named
   * atom, CA, any atom of the residue, then the smallest covering bead. Each
   * state takes the first one it has coordinates for.
   */
  std::vector<int> candidates(
      const std::string& asym_id, int seq_id, std::string_view atom_id) const
  {
    std::vector<int> found;
    auto [resv, inscode] = std::pair{seq_id, '\0'};
    if (auto it = m_auth.find({asym_id, seq_id}); it != m_auth.end()) {
      std::tie(resv, inscode) = it->second;
    }
    if (auto it = m_atoms.find({asym_id, resv, inscode}); it != m_atoms.end()) {
      for (const std::string_view want : {atom_id, std::string_view("CA")}) {
        for (const int atm : it->second) {
          if (!want.empty() && want == LexStr(m_G, m_obj.AtomInfo[atm].name)) {
            found.push_back(atm);
          }
        }
      }
      found.insert(found.end(), it->second.begin(), it->second.end());
    }
    if (auto it = m_beads.find({asym_id, seq_id}); it != m_beads.end()) {
      found.insert(found.end(), it->second.begin(), it->second.end());
    }
    std::vector<int> unique;
    for (const int atm : found) {
      if (std::find(unique.begin(), unique.end(), atm) == unique.end()) {
        unique.push_back(atm);
      }
    }
    return unique;
  }
};

/// Coordinates of an atom in a state, nullptr if it has none there
const float* coord(const ObjectMolecule& obj, int state, int atm)
{
  const auto* cs = obj.CSet[state];
  const int idx = cs ? cs->atmToIdx(atm) : -1;
  return idx < 0 ? nullptr : cs->coordPtr(idx);
}

/**
 * @brief Measures the cross-links of one state. Of a group of ambiguous
 * restraints with conditional ANY only the best is kept; rows with an end
 * that is not modeled are left out, as in the PDB-IHM validation.
 * @param links Receives the measured restraints to show
 * @return Satisfied, violated and not modeled cross-links
 */
std::array<int, 3> evaluate(const std::vector<std::vector<Ends>>& groups,
    const ObjectMolecule& obj, int state,
    const std::unordered_map<int, double>& radius, std::vector<Link>& links)
{
  std::array<int, 3> count{};
  auto modeled = [&](const std::vector<int>& atoms) {
    auto it = std::find_if(atoms.begin(), atoms.end(),
        [&](int atm) { return coord(obj, state, atm) != nullptr; });
    return it == atoms.end() ? -1 : *it;
  };
  auto radius_of = [&](int atm) {
    auto it = radius.find(atm);
    return it == radius.end() ? 0.0 : it->second;
  };

  for (const auto& group : groups) {
    std::vector<std::pair<double, Link>> measured;
    for (const auto& ends : group) {
      const int atm1 = modeled(ends.atoms[0]), atm2 = modeled(ends.atoms[1]);
      if (atm1 < 0 || atm2 < 0) {
        continue;
      }
      const float *v1 = coord(obj, state, atm1), *v2 = coord(obj, state, atm2);
      const double distance = std::sqrt(std::pow(double(v1[0]) - v2[0], 2) +
                                        std::pow(double(v1[1]) - v2[1], 2) +
                                        std::pow(double(v1[2]) - v2[2], 2));
      const double excess =
          ends.restraint->excess(distance, radius_of(atm1) + radius_of(atm2));
      measured.push_back({excess, {atm1, atm2, excess <= 0}});
    }
    if (measured.empty()) {
      ++count[2];
      continue;
    }
    if (group.front().restraint->any) {
      measured = {*std::min_element(measured.begin(), measured.end(),
          [](const auto& a, const auto& b) { return a.first < b.first; })};
    }
    const bool satisfied =
        std::all_of(measured.begin(), measured.end(),
            [](const auto& m) { return m.second.satisfied; });
    ++count[satisfied ? 0 : 1];
    for (const auto& m : measured) {
      links.push_back(m.second);
    }
  }
  return count;
}

} // namespace

pymol::Result<IhmCrossLinks> IhmShowCrossLinks(PyMOLGlobals* G,
    const char* name, std::string_view contents, std::string_view chain)
{
  pymol::cif_file cif;
  try {
    if (is_bcif(contents)
            ? !cif.parse_bcif(contents.data(), contents.size())
            : !cif.parse_string(
                  std::string(contents).c_str())) {
      return pymol::make_error("could not parse the mmCIF file");
    }
  } catch (const std::exception& e) {
    return pymol::make_error("could not parse the BinaryCIF file: ", e.what());
  }

  IhmCrossLinks result;
  std::vector<Restraint> restraints;
  for (const auto& [code, block] : cif.datablocks()) {
    restraints = read_restraints(block, result.pseudo_sites);
    if (!restraints.empty()) {
      break;
    }
  }
  result.restraints = static_cast<int>(restraints.size());
  if (const auto chains = split_ids(chain); !chains.empty()) {
    restraints.erase(
        std::remove_if(restraints.begin(), restraints.end(),
            [&](const Restraint& r) {
              return std::none_of(r.asym_ids.begin(), r.asym_ids.end(),
                  [&](const std::string& asym_id) {
                    return std::find(chains.begin(), chains.end(), asym_id) !=
                           chains.end();
                  });
            }),
        restraints.end());
  }
  if (restraints.empty()) {
    return result;
  }

  auto* obj = ExecutiveFindObject<ObjectMolecule>(G, name);
  if (!obj) {
    return pymol::make_error("not a molecular object: ", name);
  }
  Residues residues(G, *obj);
  if (residues.has_atoms() && SettingGet<bool>(G, cSetting_cif_use_auth)) {
    for (const auto& [code, block] : cif.datablocks()) {
      residues.read_auth_numbering(block);
    }
  }

  std::vector<std::vector<Ends>> groups;
  std::map<std::string, std::size_t> group_index;
  for (const auto& r : restraints) {
    auto [it, added] = group_index.try_emplace(r.group_id, groups.size());
    if (added) {
      groups.emplace_back();
    }
    auto& ends = groups[it->second].emplace_back(Ends{&r, {}});
    for (int end = 0; end < 2; ++end) {
      ends.atoms[end] =
          residues.candidates(r.asym_ids[end], r.seq_ids[end], r.atom_ids[end]);
    }
  }

  // [satisfied] -> per state, distinct atom pairs to show
  std::array<std::vector<std::vector<std::pair<int, int>>>, 2> pairs;
  pairs.fill(std::vector<std::vector<std::pair<int, int>>>(obj->NCSet));
  for (int state = 0; state < obj->NCSet; ++state) {
    std::vector<Link> links;
    result.counts.push_back(
        evaluate(groups, *obj, state, residues.radius, links));
    std::set<std::pair<int, int>> shown[2];
    for (const auto& link : links) {
      const auto pair = std::minmax(link.atm1, link.atm2);
      if (pair.first != pair.second &&
          shown[link.satisfied].insert(pair).second) {
        pairs[link.satisfied][state].push_back(pair);
      }
    }
  }

  const std::string group = std::string(name) + "_crosslinks";
  const std::array<std::string, 2> names = {
      std::string(name) + "_xl_violated", std::string(name) + "_xl_satisfied"};
  for (const auto& old : {names[1], names[0], group}) {
    static_cast<void>(ExecutiveDelete(G, old));
  }
  std::string members;
  for (const bool satisfied : {true, false}) {
    const auto& per_state = pairs[satisfied];
    if (std::all_of(per_state.begin(), per_state.end(),
            [](const auto& p) { return p.empty(); })) {
      continue;
    }
    auto* dist = ObjectDistNewFromAtomPairs(G, *obj, per_state);
    SettingCheckHandle(G, dist->Setting);
    SettingSet_color(dist->Setting.get(), cSetting_dash_color,
        satisfied ? SATISFIED_COLOR : VIOLATED_COLOR);
    SettingSet(G, dist->Setting, cSetting_dash_gap, 0.0f);
    SettingSet(G, dist->Setting, cSetting_static_singletons, false);
    ObjectSetName(dist, names[satisfied].c_str());
    ExecutiveManageObject(G, dist, false, true);
    static_cast<void>(ExecutiveSetRepVisib(G, names[satisfied], cRepLabel, 0));
    members += names[satisfied] + " ";
  }
  if (!members.empty()) {
    ExecutiveGroup(G, group, members, cExecutiveGroupAdd, true);
  }
  SceneChanged(G);
  return result;
}
