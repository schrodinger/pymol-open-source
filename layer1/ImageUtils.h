#pragma once

#include "Image.h"
#include "Result.h"
#include "Spatial.h"

struct PyMOLGlobals;

/**
 * @brief Composites an image with an overlay
 * @param image the base image
 * @param overlay the overlay image
 * @return the composited image
 */
pymol::Result<pymol::Image> PyMOLImageComposite(
    PyMOLGlobals* G, const pymol::Image& image, const pymol::Image& overlay);

/**
 * @brief Copies all of a (mono) image into another one at an offset
 * @param src image to copy
 * @param dst image to copy into
 * @param offset pixel column (x) and row (y) of `dst` that `src`'s first pixel
 * goes to
 * @note Pixels of `src` that fall outside `dst` are not copied.
 */
void PyMOLImagePaste(
    const pymol::Image& src, pymol::Image& dst, const Offset2D& offset);
