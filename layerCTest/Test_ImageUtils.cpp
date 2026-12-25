#include "ImageUtils.h"
#include "Test.h"

#include <cstdint>

using pymol::Image;

namespace
{
/// Image whose pixels are numbered 1, 2, 3, ... row by row
Image makeNumberedImage(int width, int height)
{
  Image img(width, height);
  for (int i = 0; i < width * height; ++i) {
    img.pixels()[i] = i + 1;
  }
  return img;
}

/// Checks every pixel of `dst` (zeroed before the paste) against `src`
/// pasted at `offset`
void requirePasted(const Image& src, const Image& dst, const Offset2D& offset)
{
  for (int y = 0; y < dst.getHeight(); ++y) {
    for (int x = 0; x < dst.getWidth(); ++x) {
      const int sx = x - offset.x;
      const int sy = y - offset.y;
      const bool inSrc = sx >= 0 && sx < src.getWidth() && sy >= 0 &&
                         sy < src.getHeight();
      const std::uint32_t expected =
          inSrc ? src.pixels()[sy * src.getWidth() + sx] : 0u;
      INFO("dst pixel " << x << ", " << y);
      REQUIRE(dst.pixels()[y * dst.getWidth() + x] == expected);
    }
  }
}

void checkPaste(int srcWidth, int srcHeight, int dstWidth, int dstHeight,
    const Offset2D& offset)
{
  const auto src = makeNumberedImage(srcWidth, srcHeight);
  Image dst(dstWidth, dstHeight);
  PyMOLImagePaste(src, dst, offset);
  requirePasted(src, dst, offset);
}
} // namespace

TEST_CASE("PyMOLImagePaste inside", "[ImageUtils]")
{
  checkPaste(3, 2, 8, 6, {0, 0});
  checkPaste(3, 2, 8, 6, {4, 3});
  checkPaste(8, 6, 8, 6, {0, 0});
}

TEST_CASE("PyMOLImagePaste clips to the destination", "[ImageUtils]")
{
  SECTION("left and bottom")
  {
    checkPaste(4, 3, 8, 6, {-2, -1});
  }
  SECTION("right and top")
  {
    checkPaste(4, 3, 8, 6, {6, 5});
  }
  SECTION("larger than the destination")
  {
    checkPaste(12, 9, 8, 6, {-2, -1});
  }
  SECTION("all outside")
  {
    checkPaste(4, 3, 8, 6, {8, 0});
    checkPaste(4, 3, 8, 6, {0, 6});
    checkPaste(4, 3, 8, 6, {-4, 0});
    checkPaste(4, 3, 8, 6, {0, -3});
  }
  SECTION("empty source")
  {
    checkPaste(0, 0, 8, 6, {1, 1});
  }
}

TEST_CASE("PyMOLImagePaste overlay scene strip", "[ImageUtils]")
{
  // png width=100, height=100 in the GUI with the internal GUI shown: the
  // scene's part of the overlay is a 1x64 strip, 36 pixels up
  checkPaste(1, 64, 100, 100, {0, 36});
}
