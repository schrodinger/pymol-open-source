#include <algorithm>
#include <cmath>
#include <limits>

#include "Test.h"

#include <catch2/catch_approx.hpp>

#include "Executive.h"
#include "ObjectMap.h"
#include "ObjectSlice.h"

namespace
{

/**
 * Create a managed slice through the center of a new map that spans
 * [0, size] with only a few map points, so that the map itself is tiny.
 */
ObjectSlice* makeSlice(PyMOLGlobals* G, float sizeX, float sizeY, float sizeZ)
{
  ObjectMapDesc desc{};
  desc.mode = cObjectMap_OrthoMinMaxGrid;
  desc.init_mode = 1;
  const float size[3] = {sizeX, sizeY, sizeZ};
  for (int i = 0; i < 3; ++i) {
    // 9 points with a spacing of size/8
    desc.Grid[i] = size[i] / 8;
    desc.MaxCorner[i] = desc.Grid[i] * 9;
  }

  auto map = new ObjectMap(G);
  auto ms = ObjectMapNewStateFromDesc(G, map, &desc, 0, true);
  REQUIRE(ms);
  std::copy_n(ms->Corner, 3, ms->ExtentMin);
  std::copy_n(ms->Corner + 21, 3, ms->ExtentMax);
  ms->Active = true;
  ObjectSetName(map, "map");
  ExecutiveManageObject(G, map, -1, true);

  REQUIRE(ExecutiveSliceNew(G, "slice", "map", 0, 0));
  auto slice = dynamic_cast<ObjectSlice*>(ExecutiveFindObjectByName(G, "slice"));
  REQUIRE(slice);
  REQUIRE(slice->State.size() == 1);
  return slice;
}

/// Rotate the slice plane about its x axis
void tilt(ObjectSliceState& state, float angle)
{
  const float c = std::cos(angle), s = std::sin(angle);
  const float system[9] = {1.f, 0.f, 0.f, 0.f, c, -s, 0.f, s, c};
  std::copy_n(system, 9, state.system);
}

struct Bounds {
  glm::vec3 min{std::numeric_limits<float>::max()};
  glm::vec3 max{std::numeric_limits<float>::lowest()};
};

/// Bounding box of the slice points which are inside the map
Bounds visibleBounds(const ObjectSliceState& state)
{
  Bounds bounds;
  for (int i = 0; i < state.n_points; ++i) {
    if (state.flags[i]) {
      bounds.min = glm::min(bounds.min, state.points[i]);
      bounds.max = glm::max(bounds.max, state.points[i]);
    }
  }
  return bounds;
}

constexpr int MAX_POINTS = 2000000;

} // namespace

TEST_CASE("Slice of a normal map samples on slice_grid", "[ObjectSlice]")
{
  pymol::PyMOLInstance pymol;
  auto slice = makeSlice(pymol.G(), 90.f, 60.f, 30.f);
  slice->update();

  const auto& state = slice->State[0];
  // +/- 45 A and +/- 30 A around the center, every 0.3 A. The outermost
  // samples are on the map boundary and may be rounded to either side.
  CHECK(std::abs(1 + state.max[0] - state.min[0] - 301) <= 2);
  CHECK(std::abs(1 + state.max[1] - state.min[1] - 201) <= 2);
  CHECK(state.points[1].x - state.points[0].x == Catch::Approx(0.3f).epsilon(1e-3));
}

TEST_CASE("Slice of a physically large map has a bounded grid", "[ObjectSlice]")
{
  pymol::PyMOLInstance pymol;
  // 12 million points with slice_grid=0.3
  auto slice = makeSlice(pymol.G(), 1200.f, 900.f, 300.f);
  auto& state = slice->State[0];

  SECTION("axis aligned")
  {
    slice->update();
    CHECK(state.n_points <= MAX_POINTS);
    // must not be coarser than necessary
    CHECK(state.n_points > MAX_POINTS * 0.95);

    // still covers the whole map
    const float spacing = state.points[1].x - state.points[0].x;
    const auto bounds = visibleBounds(state);
    CHECK(bounds.min.x <= spacing);
    CHECK(bounds.min.y <= spacing);
    CHECK(bounds.max.x >= 1200.f - spacing);
    CHECK(bounds.max.y >= 900.f - spacing);
  }

  SECTION("oblique")
  {
    tilt(state, 0.3f);
    slice->update();
    CHECK(state.n_points <= MAX_POINTS);
    CHECK(state.n_points > MAX_POINTS * 0.95);

    const float spacing = state.points[1].x - state.points[0].x;
    const auto bounds = visibleBounds(state);
    CHECK(bounds.min.y <= spacing);
    CHECK(bounds.max.y >= 900.f - spacing);
  }

  SECTION("slice origin outside of the map")
  {
    // the plane still cuts the map
    state.origin[0] = -300.f;
    slice->update();
    CHECK(state.n_points <= MAX_POINTS);
    CHECK(visibleBounds(state).max.x > 1190.f);
  }
}
