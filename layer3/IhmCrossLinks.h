#pragma once

#include <array>
#include <string_view>
#include <vector>

#include "Result.h"

struct PyMOLGlobals;

/**
 * @brief Cross-link restraints of an integrative (IHM) entry, as shown on its
 * model by IhmShowCrossLinks.
 */
struct IhmCrossLinks {
  /// Restraints in the entry, without those to pseudo sites
  int restraints = 0;
  /// Restraints to pseudo sites, which are skipped
  int pseudo_sites = 0;
  /// Satisfied, violated and not modeled cross-links per state; empty if
  /// no restraint is kept
  std::vector<std::array<int, 3>> counts;
};

/**
 * @brief Shows the `_ihm_cross_link_restraint` cross-links of an IHM entry on
 * its model as distance objects <name>_xl_satisfied and <name>_xl_violated per
 * state, grouped under <name>_crosslinks and replacing earlier ones.
 * @param name Molecular object of the entry
 * @param contents mmCIF or BinaryCIF file contents
 * @param chain Asym IDs separated by space, comma or "+": keep restraints
 * with either end in them, all if empty
 * @return Restraint counts and satisfaction per state
 * @note Each end is the named atom (by-atom), else CA of an atomic residue,
 * else the smallest bead that covers the residue. As in the PDB-IHM
 * validation, by-feature restraints are satisfied if the bead surfaces are
 * within the threshold, others by center distance.
 */
pymol::Result<IhmCrossLinks> IhmShowCrossLinks(PyMOLGlobals* G,
    const char* name, std::string_view contents, std::string_view chain);
