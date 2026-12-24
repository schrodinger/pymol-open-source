/*
 * Native MTZ file reader — reads reflection data and produces
 * electron density maps via the shared FFT pipeline.
 *
 * MTZ format reference: CCP4 documentation
 * https://www.ccp4.ac.uk/html/mtzformat.html
 *
 * (c) Schrodinger, Inc.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

#include <glm/glm.hpp>

#include "os_predef.h"
#include "os_std.h"

#include "Err.h"
#include "Feedback.h"
#include "MapFFT.h"
#include "ObjectMap.h"
#include "Symmetry.h"

namespace
{

/**
 * @brief MTZ column metadata
 */
struct MTZColumn {
  std::string label;
  char type{}; ///< Column type: H, F, P, W, Q, etc.
  float min{};
  float max{};
  int dataset_id{};
};

/**
 * @brief MTZ dataset metadata
 */
struct MTZDataset {
  int id{};
  std::string project;
  std::string crystal;
  std::string name;
  float cell[6]{};
  float wavelength{};
};

/**
 * @brief Parsed MTZ file data
 */
struct MTZFile {
  int ncols{};
  int nrefl{};
  int nbatches{};
  float cell[6]{};
  std::string space_group;
  int space_group_number{};
  float reso_min_inv_sq{};
  float reso_max_inv_sq{};
  float missing_flag{};
  bool has_missing_flag{};
  std::vector<MTZColumn> columns;
  std::vector<MTZDataset> datasets;
  std::vector<std::vector<float>> column_data; ///< [col_idx][refl_idx]

  /// @brief Find column index by label, returns -1 if not found
  int findColumn(const std::string& label) const
  {
    for (int i = 0; i < static_cast<int>(columns.size()); ++i) {
      if (columns[i].label == label) {
        return i;
      }
    }
    return -1;
  }

  /// @brief Find column index by label suffix (e.g. "FWT" matches
  /// "crystal/dataset/FWT")
  int findColumnBySuffix(const std::string& suffix) const
  {
    for (int i = 0; i < static_cast<int>(columns.size()); ++i) {
      if (columns[i].label == suffix) {
        return i;
      }
      auto pos = columns[i].label.rfind('/');
      if (pos != std::string::npos &&
          columns[i].label.substr(pos + 1) == suffix) {
        return i;
      }
    }
    return -1;
  }
};

/**
 * @brief Whether the host is little endian (C++17 stand-in for std::endian)
 */
static bool IsHostLittleEndian()
{
  const std::uint16_t probe = 1;
  return *reinterpret_cast<const std::uint8_t*>(&probe) == 1;
}

/**
 * @brief Swap bytes for endian conversion
 */
static void SwapBytes4(void* ptr, int count)
{
  auto* p = static_cast<char*>(ptr);
  for (int i = 0; i < count; ++i) {
    std::swap(p[0], p[3]);
    std::swap(p[1], p[2]);
    p += 4;
  }
}

/**
 * @brief Parse an MTZ file
 * @param filename Path to the MTZ file
 * @return Parsed MTZ data or error
 */
static pymol::Result<MTZFile> ParseMTZ(const std::string& filename)
{
  std::ifstream file(filename, std::ios::binary);
  if (!file) {
    return pymol::make_error("Cannot open MTZ file: ", filename);
  }

  // Read magic number "MTZ "
  char magic[4];
  file.read(magic, 4);
  if (std::strncmp(magic, "MTZ ", 4) != 0) {
    return pymol::make_error("Not an MTZ file (bad magic): ", filename);
  }

  // Header offset (in 4-byte words, 1-based)
  int32_t header_offset;
  file.read(reinterpret_cast<char*>(&header_offset), 4);

  // Machine stamp at offset 8
  uint8_t stamp[4];
  file.read(reinterpret_cast<char*>(stamp), 4);

  // Determine byte order from machine stamp
  bool swap_bytes = false;
  int stamp_val = (stamp[0] >> 4) & 0x0F;
  if (stamp_val == 1) {
    // Big endian file
    swap_bytes = IsHostLittleEndian();
  } else if (stamp_val == 4) {
    // Little endian file
    swap_bytes = !IsHostLittleEndian();
  }

  if (swap_bytes) {
    SwapBytes4(&header_offset, 1);
  }

  MTZFile mtz;

  // Read reflection data: starts at offset 80 bytes (20 words),
  // header_offset is 1-based word offset to header start.
  // We'll read the header first, then come back for data.

  // Seek to header
  auto header_byte_offset = static_cast<std::streamoff>(header_offset - 1) * 4;
  file.seekg(header_byte_offset);

  if (!file) {
    return pymol::make_error("MTZ header offset out of range");
  }

  // Parse header records (80 bytes each, space-padded)
  std::string current_line;
  current_line.resize(80);

  while (file.read(current_line.data(), 80)) {
    // Trim trailing spaces/nulls
    auto line = current_line;
    auto end = line.find_last_not_of(" \0");
    if (end != std::string::npos) {
      line.resize(end + 1);
    }

    if (line.substr(0, 3) == "END") {
      break;
    }

    auto space = line.find(' ');
    if (space == std::string::npos) {
      continue;
    }
    auto keyword = line.substr(0, space);
    auto rest = line.substr(space + 1);

    // Trim leading spaces from rest
    auto first_non_space = rest.find_first_not_of(' ');
    if (first_non_space != std::string::npos) {
      rest = rest.substr(first_non_space);
    }

    if (keyword == "NCOL") {
      if (sscanf(rest.c_str(), "%d %d %d", &mtz.ncols, &mtz.nrefl,
              &mtz.nbatches) != 3) {
        return pymol::make_error("Bad NCOL record in MTZ header");
      }
    } else if (keyword == "CELL") {
      if (sscanf(rest.c_str(), "%f %f %f %f %f %f", &mtz.cell[0], &mtz.cell[1],
              &mtz.cell[2], &mtz.cell[3], &mtz.cell[4], &mtz.cell[5]) != 6) {
        return pymol::make_error("Bad CELL record in MTZ header");
      }
    } else if (keyword == "RESO") {
      if (sscanf(rest.c_str(), "%f %f", &mtz.reso_min_inv_sq,
              &mtz.reso_max_inv_sq) != 2) {
        return pymol::make_error("Bad RESO record in MTZ header");
      }
    } else if (keyword == "VALM") {
      if (sscanf(rest.c_str(), "%f", &mtz.missing_flag) == 1) {
        mtz.has_missing_flag = true;
      }
    } else if (keyword == "SYMINF") {
      // Format: nsym nprim lattice groupnum 'space_group' point_group
      // Find the space group name between single quotes
      auto q1 = rest.find('\'');
      auto q2 = rest.rfind('\'');
      if (q1 != std::string::npos && q2 != std::string::npos && q2 > q1) {
        mtz.space_group = rest.substr(q1 + 1, q2 - q1 - 1);
      }
      // Also try to get the space group number
      int nsym, nprim;
      char lattice;
      int groupnum;
      if (sscanf(rest.c_str(), "%d %d %c %d", &nsym, &nprim, &lattice,
              &groupnum) >= 4) {
        mtz.space_group_number = groupnum;
      }
    } else if (keyword == "COLUMN" || keyword == "COL") {
      MTZColumn col;
      char label[32], type_char;
      float cmin, cmax;
      int dataset_id;
      if (sscanf(rest.c_str(), "%31s %c %f %f %d", label, &type_char, &cmin,
              &cmax, &dataset_id) >= 4) {
        col.label = label;
        col.type = type_char;
        col.min = cmin;
        col.max = cmax;
        col.dataset_id = dataset_id;
        mtz.columns.push_back(std::move(col));
      }
    } else if (keyword == "PROJECT") {
      int id;
      char name[256];
      if (sscanf(rest.c_str(), "%d %255[^\n]", &id, name) >= 2) {
        auto& ds = [&]() -> MTZDataset& {
          for (auto& d : mtz.datasets) {
            if (d.id == id)
              return d;
          }
          mtz.datasets.push_back({});
          mtz.datasets.back().id = id;
          return mtz.datasets.back();
        }();
        ds.project = name;
      }
    } else if (keyword == "CRYSTAL") {
      int id;
      char name[256];
      if (sscanf(rest.c_str(), "%d %255[^\n]", &id, name) >= 2) {
        for (auto& d : mtz.datasets) {
          if (d.id == id) {
            d.crystal = name;
            break;
          }
        }
      }
    } else if (keyword == "DATASET") {
      int id;
      char name[256];
      if (sscanf(rest.c_str(), "%d %255[^\n]", &id, name) >= 2) {
        auto& ds = [&]() -> MTZDataset& {
          for (auto& d : mtz.datasets) {
            if (d.id == id)
              return d;
          }
          mtz.datasets.push_back({});
          mtz.datasets.back().id = id;
          return mtz.datasets.back();
        }();
        ds.name = name;
      }
    } else if (keyword == "DCELL") {
      int id;
      float c[6];
      if (sscanf(rest.c_str(), "%d %f %f %f %f %f %f", &id, &c[0], &c[1], &c[2],
              &c[3], &c[4], &c[5]) == 7) {
        for (auto& d : mtz.datasets) {
          if (d.id == id) {
            std::copy(c, c + 6, d.cell);
            break;
          }
        }
      }
    } else if (keyword == "DWAVEL") {
      int id;
      float wl;
      if (sscanf(rest.c_str(), "%d %f", &id, &wl) == 2) {
        for (auto& d : mtz.datasets) {
          if (d.id == id) {
            d.wavelength = wl;
            break;
          }
        }
      }
    }
  }

  if (mtz.ncols <= 0 || mtz.nrefl <= 0) {
    return pymol::make_error("MTZ file has no reflection data");
  }

  if (static_cast<int>(mtz.columns.size()) != mtz.ncols) {
    return pymol::make_error("MTZ column count mismatch: header says ",
        mtz.ncols, " but found ", mtz.columns.size(), " COL records");
  }

  // Read reflection data
  // Data starts at byte 80 (after the 20-word header preamble)
  constexpr std::size_t REFL_DATA_START = 20 * sizeof(std::uint32_t);
  file.seekg(REFL_DATA_START);
  mtz.column_data.resize(mtz.ncols);
  for (auto& col : mtz.column_data) {
    col.resize(mtz.nrefl);
  }

  // Data is stored as nrefl records, each containing ncols floats
  std::vector<float> record(mtz.ncols);
  for (int r = 0; r < mtz.nrefl; ++r) {
    file.read(
        reinterpret_cast<char*>(record.data()), mtz.ncols * sizeof(float));
    if (!file) {
      return pymol::make_error(
          "MTZ file truncated at reflection ", r, " of ", mtz.nrefl);
    }
    if (swap_bytes) {
      SwapBytes4(record.data(), mtz.ncols);
    }
    for (int c = 0; c < mtz.ncols; ++c) {
      mtz.column_data[c][r] = record[c];
    }
  }

  return mtz;
}

/**
 * @brief Known map coefficient column name pairs
 */
struct MapColNames {
  const char* amp;
  const char* phase;
  const char* type; ///< "2fofc" or "fofc"
};

// clang-format off
static constexpr MapColNames known_map_columns[] = {
    // Refmac
    {"FWT",       "PHWT",       "2fofc"},
    {"DELFWT",    "PHDELWT",    "fofc"},
    // Phenix
    {"2FOFCWT",   "PH2FOFCWT",  "2fofc"},
    {"FOFCWT",    "PHFOFCWT",   "fofc"},
    // Phenix (no fill)
    {"2FOFCWT_no_fill", "PH2FOFCWT_no_fill", "2fofc"},
    {"FOFCWT_no_fill",  "PHFOFCWT_no_fill",  "fofc"},
};
// clang-format on

/**
 * @brief Indices and suffix for a detected map coefficient column pair
 */
struct MapColumnMatch {
  int amp_col;        ///< amplitude column index
  int phase_col;      ///< phase column index
  std::string suffix; ///< map type name (e.g. "2fofc", "fofc", or "FP_PHIC")
};

/**
 * @brief Columns to use when generating a single map
 */
struct MapGenSpec {
  int amp_col;        ///< amplitude column index
  int phase_col;      ///< phase column index
  int fom_col;        ///< FOM/weight column index (-1 if none)
  std::string suffix; ///< map name suffix (empty if user-specified)
};

/**
 * @brief Auto-detect map coefficient columns in an MTZ file
 * @return Vector of matched column pairs
 */
static std::vector<MapColumnMatch> GuessMapColumns(const MTZFile& mtz)
{
  std::vector<MapColumnMatch> result;

  for (const auto& known : known_map_columns) {
    int amp_idx = mtz.findColumn(known.amp);
    int phase_idx = mtz.findColumn(known.phase);
    if (amp_idx >= 0 && phase_idx >= 0) {
      // Check we haven't already found this map type
      bool already_found = false;
      for (const auto& match : result) {
        if (match.suffix == known.type) {
          already_found = true;
          break;
        }
      }
      if (!already_found) {
        result.push_back({amp_idx, phase_idx, known.type});
      }
    }
  }

  // Fallback: pair all F-type columns with P-type columns
  if (result.empty()) {
    for (int i = 0; i < static_cast<int>(mtz.columns.size()); ++i) {
      if (mtz.columns[i].type != 'F') {
        continue;
      }
      for (int j = 0; j < static_cast<int>(mtz.columns.size()); ++j) {
        if (mtz.columns[j].type != 'P') {
          continue;
        }
        // Same dataset?
        if (mtz.columns[i].dataset_id != mtz.columns[j].dataset_id) {
          continue;
        }
        auto name = mtz.columns[i].label + "_" + mtz.columns[j].label;
        result.push_back({i, j, name});
      }
    }
  }

  return result;
}

/**
 * @brief Extract reflections from MTZ column data
 * @param mtz The parsed MTZ file
 * @param h_col Index of H column
 * @param k_col Index of K column
 * @param l_col Index of L column
 * @param amp_col Index of amplitude column
 * @param phase_col Index of phase column
 * @param fom_col Index of FOM column (-1 if none)
 * @return Vector of ReflectionInfo
 */
static std::vector<ReflectionInfo> ExtractReflections(const MTZFile& mtz,
    int h_col, int k_col, int l_col, int amp_col, int phase_col,
    int fom_col = -1)
{
  std::vector<ReflectionInfo> reflections;
  reflections.reserve(mtz.nrefl);

  for (int i = 0; i < mtz.nrefl; ++i) {
    float amp = mtz.column_data[amp_col][i];
    float phase = mtz.column_data[phase_col][i];

    float h = mtz.column_data[h_col][i];
    float k = mtz.column_data[k_col][i];
    float l = mtz.column_data[l_col][i];

    // Skip missing/invalid values
    if (std::isnan(h) || std::isnan(k) || std::isnan(l) || std::isnan(amp) ||
        std::isnan(phase)) {
      continue;
    }
    if (mtz.has_missing_flag) {
      if (amp == mtz.missing_flag || phase == mtz.missing_flag ||
          h == mtz.missing_flag || k == mtz.missing_flag ||
          l == mtz.missing_flag) {
        continue;
      }
    }

    ReflectionInfo refl;
    refl.hkl = glm::ivec3(std::lround(h), std::lround(k), std::lround(l));
    refl.fwt = amp;
    refl.phwt = phase;
    refl.fom = (fom_col >= 0) ? mtz.column_data[fom_col][i] : 1.0f;

    reflections.push_back(refl);
  }

  return reflections;
}

} // anonymous namespace

pymol::Result<std::vector<NamedMap>> ObjectMapReadMTZ(PyMOLGlobals* G,
    const std::string& filename, const std::string& amplitudes,
    const std::string& phases, const std::string& weights, int quiet)
{
  auto mtz_result = ParseMTZ(filename);
  p_return_if_error(mtz_result);
  auto& mtz = mtz_result.result();

  // Find H, K, L columns
  int h_col = mtz.findColumn("H");
  int k_col = mtz.findColumn("K");
  int l_col = mtz.findColumn("L");
  if (h_col < 0 || k_col < 0 || l_col < 0) {
    return pymol::make_error("MTZ file missing H, K, or L columns");
  }

  // Determine cell parameters — use global CELL, fall back to first DCELL
  float cell[6];
  bool have_cell = false;
  if (mtz.cell[0] > 0) {
    std::copy(mtz.cell, mtz.cell + 6, cell);
    have_cell = true;
  }
  if (!have_cell) {
    for (const auto& ds : mtz.datasets) {
      if (ds.cell[0] > 0) {
        std::copy(ds.cell, ds.cell + 6, cell);
        have_cell = true;
        break;
      }
    }
  }
  if (!have_cell) {
    return pymol::make_error("MTZ file has no unit cell parameters");
  }

  // Determine which columns to use
  std::vector<MapGenSpec> maps_to_generate;

  if (!amplitudes.empty() && !phases.empty()) {
    // User specified columns explicitly
    int amp_col = mtz.findColumnBySuffix(amplitudes);
    int phase_col = mtz.findColumnBySuffix(phases);
    if (amp_col < 0) {
      return pymol::make_error("MTZ amplitude column not found: ", amplitudes);
    }
    if (phase_col < 0) {
      return pymol::make_error("MTZ phase column not found: ", phases);
    }
    int fom_col = -1;
    if (!weights.empty()) {
      fom_col = mtz.findColumnBySuffix(weights);
    }
    maps_to_generate.push_back({amp_col, phase_col, fom_col, ""});
  } else {
    // Auto-detect
    auto guessed = GuessMapColumns(mtz);
    if (guessed.empty()) {
      return pymol::make_error(
          "Could not auto-detect map coefficient columns in MTZ file");
    }
    for (const auto& [amp, phase, suffix] : guessed) {
      maps_to_generate.push_back({amp, phase, -1, suffix});
    }
  }

  if (!quiet) {
    PRINTFB(G, FB_ObjectMap, FB_Actions)
    " ObjectMapReadMTZ: reading %d reflections, %d columns from \"%s\"\n",
        mtz.nrefl, mtz.ncols, filename.c_str() ENDFB(G);
    PRINTFB(G, FB_ObjectMap, FB_Actions)
    " ObjectMapReadMTZ: cell %.2f %.2f %.2f  %.2f %.2f %.2f  spacegroup "
    "\"%s\"\n",
        cell[0], cell[1], cell[2], cell[3], cell[4], cell[5],
        mtz.space_group.c_str() ENDFB(G);
  }

  // Generate one ObjectMap per column pair
  std::vector<NamedMap> result;

  for (const auto& [amp_col, phase_col, fom_col, suffix] : maps_to_generate) {
    if (!quiet) {
      PRINTFB(G, FB_ObjectMap, FB_Actions)
      " ObjectMapReadMTZ: generating map%s from %s (amp) %s (phase)%s\n",
          suffix.empty() ? "" : (" \"" + suffix + "\"").c_str(),
          mtz.columns[amp_col].label.c_str(),
          mtz.columns[phase_col].label.c_str(),
          fom_col >= 0
              ? (" " + mtz.columns[fom_col].label + " (weight)").c_str()
              : "" ENDFB(G);
    }

    auto reflections = ExtractReflections(
        mtz, h_col, k_col, l_col, amp_col, phase_col, fom_col);
    if (reflections.empty()) {
      continue;
    }

    auto sym = std::make_unique<CSymmetry>(G);
    sym->Crystal.setDims(cell);
    sym->Crystal.setAngles(cell + 3);
    if (!mtz.space_group.empty()) {
      sym->setSpaceGroup(mtz.space_group.c_str());
    }

    auto reciprocal_space_params = CalculateReciprocalSpaceParam(sym->Crystal);
    auto density_map = FourierTransformReflectionsToMap(
        G, *sym, reflections, reciprocal_space_params);

    auto* I = new ObjectMap(G);
    initializeTTT44f(I->TTT);
    I->TTTFlag = false;
    I->State.push_back(ObjectMapStateFromField(G, density_map, std::move(sym)));
    ObjectMapUpdateExtents(I);

    result.push_back({suffix, I});
  }

  if (result.empty()) {
    return pymol::make_error("No valid reflections found in MTZ file");
  }

  return result;
}
