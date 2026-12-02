/*
 * Shared FFT pipeline types and functions for map generation
 * from reflection data (CIF structure factors, MTZ files, etc.)
 *
 * (c) Schrodinger, Inc.
 */

#pragma once

#include <complex>
#include <memory>
#include <vector>

#include <glm/glm.hpp>

#include "Field.h"

struct PyMOLGlobals;
struct CSymmetry;
struct CCrystal;
struct ObjectMapState;

/**
 * @brief Structure to hold reciprocal space parameters
 */
struct ReciprocalSpaceParams {
  glm::vec3 abc{};
  glm::vec3 angles{};
  float volume{};
};

/**
 * @brief Structure to hold reflection information
 */
struct ReflectionInfo {
  glm::ivec3 hkl{};
  float fwt{};
  float phwt{};
  float fom{};
};

/**
 * @brief Structure to hold symmetry matrices in GLM format
 */
struct SymMatsGLM {
  glm::mat3 rot;
  glm::vec3 trans;
};

/**
 * @brief Calculate the reciprocal space parameters for a given crystal
 * @param crystal The crystal object
 * @return The reciprocal space parameters
 */
ReciprocalSpaceParams CalculateReciprocalSpaceParam(const CCrystal& crystal);

/**
 * @brief Calculate the squared distance in reciprocal space for a given hkl
 * @param param The reciprocal space parameters
 * @param hkl The Miller indices
 * @return The squared distance in reciprocal space
 */
float CalculateReciprocalSpaceDistanceSquared(
    const ReciprocalSpaceParams& param, const glm::vec3& hkl);

/**
 * @brief Fourier transform a vector of reflections to a density map
 * @param G PyMOL globals
 * @param symmetry The symmetry object
 * @param reflections Vector of reflection data
 * @param reciprocal_space_params The reciprocal space parameters
 * @return A CFieldTyped<float> representing the density map
 */
CFieldTyped<float> FourierTransformReflectionsToMap(PyMOLGlobals* G,
    const CSymmetry& symmetry,
    const std::vector<ReflectionInfo>& reflections,
    const ReciprocalSpaceParams& reciprocal_space_params);

/**
 * @brief Create an ObjectMapState from a density field and symmetry
 */
ObjectMapState ObjectMapStateFromField(PyMOLGlobals* G,
    const CFieldTyped<float>& map, std::unique_ptr<CSymmetry> sym);
