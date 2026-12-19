#include "Test.h"

#include "Extrude.h"
#include "Vector.h"

#include <cmath>

namespace test_extrude
{
constexpr int RING_POINTS = 65;

/**
 * @brief Extrusion along a closed, non-planar ring whose last point is its
 * first, with one tangent at both ends (as RepCartoon makes for cyclic
 * peptides). Carried frames come back twisted by about 25 degrees.
 */
static CExtrude* NewRing(PyMOLGlobals* G)
{
  auto* ex = ExtrudeNew(G);
  ExtrudeAllocPointsNormalsColors(ex, RING_POINTS);
  for (int a = 0; a < RING_POINTS; ++a) {
    float const t = 2.0F * static_cast<float>(cPI) * (a % (RING_POINTS - 1)) /
                    (RING_POINTS - 1);
    float const p[3] = {
        std::cos(t), std::sin(t), std::sin(t) + 0.5F * std::sin(2.0F * t)};
    copy3f(p, ex->p + 3 * a);
  }
  ExtrudeComputeTangents(ex);
  float* const first = ex->n;
  float* const last = ex->n + 9 * (RING_POINTS - 1);
  add3f(first, last, first);
  normalize3f(first);
  copy3f(first, last);
  return ex;
}

TEST_CASE(
    "ExtrudeBuildNormals1f matches a closed ring's end frames", "[Extrude]")
{
  pymol::PyMOLInstance pymol;
  auto G = pymol.G();
  auto* ex = NewRing(G);
  float const* const first = ex->n;
  float const* const last = ex->n + 9 * (RING_POINTS - 1);

  ExtrudeBuildNormals1f(ex);
  CHECK(dot_product3f(first + 3, last + 3) < 0.95F);

  ExtrudeBuildNormals1f(ex, true);
  for (int c = 0; c < 9; c += 3) {
    CHECK(diff3f(first + c, last + c) < 1e-4F);
  }
  for (int a = 0; a < RING_POINTS; ++a) {
    float const* const frame = ex->n + 9 * a;
    float cross[3];
    cross_product3f(frame, frame + 3, cross);
    CHECK(std::abs(length3f(frame + 3) - 1.0F) < 1e-4F);
    CHECK(std::abs(dot_product3f(frame, frame + 3)) < 1e-4F);
    CHECK(diff3f(cross, frame + 6) < 1e-4F);
  }
  ExtrudeFree(ex);
}
} // namespace test_extrude
