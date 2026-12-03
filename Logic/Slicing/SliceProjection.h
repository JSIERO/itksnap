#ifndef SLICEPROJECTION_H
#define SLICEPROJECTION_H

#include <cmath>
#include <algorithm>

/**
 * Thick-slab projection shown in the orthogonal 2D slice views.
 *
 * In any mode other than SLICE_PROJECTION_NONE, each 2D view shows the
 * minimum, maximum or mean intensity over a slab of voxels centred on the
 * cursor slice, along the axis perpendicular to the view. The slab has an
 * odd number of slices, computed from a thickness in mm by
 * SliceProjectionSlabHalfWidth. Label (segmentation) layers are never
 * projected.
 */
enum SliceProjectionMode
{
  SLICE_PROJECTION_NONE = 0, // ordinary single slice
  SLICE_PROJECTION_MIN,      // MinIP: minimum intensity projection
  SLICE_PROJECTION_MAX,      // MaxIP: maximum intensity projection
  SLICE_PROJECTION_MEAN      // mean intensity over the slab
};

/**
 * Half-width of the slab, in voxels, for a slab thickness in mm and the voxel
 * spacing along the slicing axis. The slab is [index - h, index + h], i.e.
 * 2h + 1 slices, with 2h + 1 = 2 * (max(round(mm / spacing), 1) / 2) + 1.
 * Returns 0 (single slice) for mode NONE or invalid input.
 */
inline int
SliceProjectionSlabHalfWidth(int mode, double thickness_mm, double spacing)
{
  if (mode == SLICE_PROJECTION_NONE || !(thickness_mm > 0.0) || !(spacing > 0.0))
    return 0;
  long n = std::max(std::lround(thickness_mm / spacing), 1L);
  return static_cast<int>(n / 2);
}

/** Short label for the mode, as shown in the GUI */
inline const char *
SliceProjectionModeName(int mode)
{
  switch (mode)
  {
    case SLICE_PROJECTION_MIN:  return "MinIP";
    case SLICE_PROJECTION_MAX:  return "MaxIP";
    case SLICE_PROJECTION_MEAN: return "Mean";
    default:                    return "Slice";
  }
}

#endif // SLICEPROJECTION_H
