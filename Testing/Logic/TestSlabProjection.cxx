// Test of the thick-slab projection (MinIP / MaxIP / Mean) in IRISSlicer.
//
// A small 3D image with known values is sliced along each axis, with forward
// and reversed traversal, at slices in the middle, at the edges and outside of
// the image. Each output is compared with a brute-force projection computed
// here directly from the voxels, which also checks the slab rule
// 2h + 1 = 2 * (max(round(mm / spacing), 1) / 2) + 1.

#include <iostream>
#include <cmath>
#include <algorithm>
#include <limits>
#include <itkImage.h>
#include "IRISSlicer.h"

static int g_failures = 0;

template <class TPixel>
int TestOneImage(const char *type_name)
{
  typedef itk::Image<TPixel, 3> ImageType;
  typedef itk::Image<TPixel, 2> SliceType;
  typedef IRISSlicer<ImageType, SliceType, ImageType> SlicerType;

  // Image of 5 x 6 x 7 voxels with anisotropic spacing
  typename ImageType::Pointer img = ImageType::New();
  typename ImageType::SizeType size = {{5, 6, 7}};
  img->SetRegions(typename ImageType::RegionType(size));
  double spacing[3] = {0.5, 1.0, 0.75};
  img->SetSpacing(spacing);
  img->Allocate();

  // Values that vary along every axis, plus a dark and a bright voxel
  for (unsigned int z = 0; z < size[2]; z++)
    for (unsigned int y = 0; y < size[1]; y++)
      for (unsigned int x = 0; x < size[0]; x++)
      {
        typename ImageType::IndexType idx;
        idx[0] = x; idx[1] = y; idx[2] = z;
        img->SetPixel(idx, static_cast<TPixel>(100 + 3 * x + 7 * ((y * 5) % 6) + 11 * ((z * 3) % 7)));
      }
  typename ImageType::IndexType dark, bright;
  dark[0] = 2; dark[1] = 3; dark[2] = 4;
  bright[0] = 1; bright[1] = 4; bright[2] = 2;
  img->SetPixel(dark, static_cast<TPixel>(5));
  img->SetPixel(bright, static_cast<TPixel>(250));

  const int modes[] = { SLICE_PROJECTION_NONE, SLICE_PROJECTION_MIN,
                        SLICE_PROJECTION_MAX, SLICE_PROJECTION_MEAN };
  const double thicknesses[] = { 0.4, 1.0, 1.6, 2.5, 3.0, 20.0 };

  for (unsigned int sAxis = 0; sAxis < 3; sAxis++)
  {
    unsigned int pAxis = (sAxis + 1) % 3, lAxis = (sAxis + 2) % 3;
    long nSlices = size[sAxis];

    for (int fwd = 0; fwd < 4; fwd++)
    {
      bool pixFwd = (fwd & 1) == 0, lineFwd = (fwd & 2) == 0;

      for (int mode : modes)
        for (double mm : thicknesses)
          for (long slice = -1; slice <= nSlices; slice++)
          {
            typename SlicerType::Pointer slicer = SlicerType::New();
            slicer->SetInput(img);
            slicer->SetSliceDirectionImageAxis(sAxis);
            slicer->SetPixelDirectionImageAxis(pAxis);
            slicer->SetLineDirectionImageAxis(lAxis);
            slicer->SetPixelTraverseForward(pixFwd);
            slicer->SetLineTraverseForward(lineFwd);
            slicer->SetSliceIndex((int) slice);
            slicer->SetProjectionMode(mode);
            slicer->SetSlabThickness(mm);
            slicer->Update();
            SliceType *out = slicer->GetOutput();

            // Expected half-width of the slab
            int half = 0;
            if (mode != SLICE_PROJECTION_NONE)
              half = (int) (std::max(std::lround(mm / spacing[sAxis]), 1L) / 2);
            if (slicer->GetSlabHalfWidth() != half)
            {
              std::cerr << type_name << ": wrong slab half-width " << slicer->GetSlabHalfWidth()
                        << ", expected " << half << " (axis " << sAxis << ", " << mm << " mm)" << std::endl;
              g_failures++;
            }

            bool inside = slice >= 0 && slice < nSlices;
            long k0 = std::max(slice - half, 0L), k1 = std::min(slice + half, nSlices - 1);

            for (unsigned int j = 0; j < size[lAxis]; j++)
              for (unsigned int i = 0; i < size[pAxis]; i++)
              {
                typename SliceType::IndexType oidx;
                oidx[0] = i; oidx[1] = j;
                double got = static_cast<double>(out->GetPixel(oidx));

                double expected = 0.0;
                if (inside)
                {
                  typename ImageType::IndexType v;
                  v[pAxis] = pixFwd ? i : size[pAxis] - 1 - i;
                  v[lAxis] = lineFwd ? j : size[lAxis] - 1 - j;

                  double lo = std::numeric_limits<double>::infinity(), hi = -lo, sum = 0.0;
                  long ka = (mode == SLICE_PROJECTION_NONE) ? slice : k0;
                  long kb = (mode == SLICE_PROJECTION_NONE) ? slice : k1;
                  for (long k = ka; k <= kb; k++)
                  {
                    v[sAxis] = k;
                    double x = static_cast<double>(img->GetPixel(v));
                    lo = std::min(lo, x);
                    hi = std::max(hi, x);
                    sum += x;
                  }
                  switch (mode)
                  {
                    case SLICE_PROJECTION_MIN:  expected = lo; break;
                    case SLICE_PROJECTION_MAX:  expected = hi; break;
                    case SLICE_PROJECTION_MEAN: expected = sum / (kb - ka + 1); break;
                    default:                    expected = lo; break;
                  }
                  if (std::numeric_limits<TPixel>::is_integer)
                    expected = std::floor(expected + 0.5);
                }

                if (std::fabs(got - expected) > 1e-4 * (1.0 + std::fabs(expected)))
                {
                  std::cerr << type_name << ": mismatch, mode " << SliceProjectionModeName(mode)
                            << ", axis " << sAxis << ", traversal " << fwd << ", " << mm
                            << " mm, slice " << slice << ", pixel (" << i << "," << j
                            << "): got " << got << ", expected " << expected << std::endl;
                  if (++g_failures > 20)
                    return g_failures;
                }
              }
          }
    }
  }
  return g_failures;
}

int main(int, char *[])
{
  TestOneImage<float>("float");
  TestOneImage<unsigned short>("unsigned short");

  if (g_failures)
  {
    std::cerr << "TestSlabProjection: " << g_failures << " failure(s)" << std::endl;
    return EXIT_FAILURE;
  }
  std::cout << "TestSlabProjection: all checks passed" << std::endl;
  return EXIT_SUCCESS;
}
