/*=========================================================================

  Program:   ITK-SNAP
  Module:    $RCSfile: IRISSlicer.txx,v $
  Language:  C++
  Date:      $Date: 2007/12/30 04:05:15 $
  Version:   $Revision: 1.6 $
  Copyright (c) 2007 Paul A. Yushkevich

  This file is part of ITK-SNAP

  ITK-SNAP is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with this program.  If not, see <http://www.gnu.org/licenses/>.

  -----

  Copyright (c) 2003 Insight Software Consortium. All rights reserved.
  See ITKCopyright.txt or http://www.itk.org/HTML/Copyright.htm for details.

  This software is distributed WITHOUT ANY WARRANTY; without even
  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
  PURPOSE.  See the above copyright notices for more information.

=========================================================================*/
#include "itkDefaultPixelAccessor.h"
#include "itkDefaultPixelAccessorFunctor.h"
#include "itkImageAdaptor.h"
#include "itkImage.h"
#include "itkVectorImage.h"
#include "itkVectorImageToImageAdaptor.h"
#include "itkVariableLengthVector.h"
#include <cmath>
#include <limits>
#include <type_traits>
#include <vector>

/**
 * Per-component access to output pixels for the slab projection. Scalar
 * pixels have one component; VariableLengthVector pixels (multi-component
 * images) are projected per component. Other pixel types are not supported
 * and fall back to an ordinary single slice.
 */
template <class TPixel>
struct IRISSlabPixelTraits
{
  static constexpr bool Supported = std::is_arithmetic<TPixel>::value;
  template <class V> static double Get(const V &v, unsigned int) { return static_cast<double>(v); }
  static void Make(TPixel &, unsigned int) {}
  static void Set(TPixel &out, unsigned int, double x)
  {
    if constexpr (std::is_integral<TPixel>::value)
      out = static_cast<TPixel>(std::floor(x + 0.5));
    else
      out = static_cast<TPixel>(x);
  }
};

template <class TComponent>
struct IRISSlabPixelTraits< itk::VariableLengthVector<TComponent> >
{
  typedef itk::VariableLengthVector<TComponent> PixelType;
  static constexpr bool Supported = std::is_arithmetic<TComponent>::value;
  template <class V> static double Get(const V &v, unsigned int c) { return static_cast<double>(v[c]); }
  static void Make(PixelType &out, unsigned int n) { out.SetSize(n); }
  static void Set(PixelType &out, unsigned int c, double x)
  {
    if constexpr (std::is_integral<TComponent>::value)
      out[c] = static_cast<TComponent>(std::floor(x + 0.5));
    else
      out[c] = static_cast<TComponent>(x);
  }
};

template <class TImage>
class IRISSlicerComponentHelper
{
public:
  static void SetImageComponents(TImage *image, unsigned int n) {}
};

template <class TPixel, unsigned int VDim>
class IRISSlicerComponentHelper< itk::VectorImage<TPixel, VDim> >
{
public:
  static void SetImageComponents(itk::VectorImage<TPixel, VDim> *image, unsigned int n)
  {
    image->SetNumberOfComponentsPerPixel(n);
  }
};


template <class TInputImage, class TOutputImage, class TPreviewImage>
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::IRISSlicer()
{
  // Two inputs are allowed (second being the preview input)
  this->SetNumberOfIndexedInputs(2);
  this->SetPreviewInput(NULL);

  // There is a single input to the filter
  this->SetNumberOfRequiredInputs(1);

  // There are three outputs from the filter
  this->SetNumberOfRequiredOutputs(1);

  // Initialize the slice to be along the z-direction in the image
  m_SliceDirectionImageAxis = 2;
  m_LineDirectionImageAxis = 1;
  m_PixelDirectionImageAxis = 0;

  m_PixelTraverseForward = true;
  m_LineTraverseForward = true;

  // Initialize to a zero slice index
  m_SliceIndex = 0;

  m_BypassMainInput = false;

  // No projection by default: an ordinary single slice
  m_ProjectionMode = SLICE_PROJECTION_NONE;
  m_SlabThickness = 3.0;
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
int
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::GetSlabHalfWidth() const
{
  const InputImageType *input = this->GetInput();
  if(!input || m_SliceDirectionImageAxis > 2)
    return 0;
  return SliceProjectionSlabHalfWidth(
        m_ProjectionMode, m_SlabThickness, input->GetSpacing()[m_SliceDirectionImageAxis]);
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::GenerateOutputInformation()
{
  // Get pointers to the inputs and outputs
  typename Superclass::InputImageConstPointer inputPtr = this->GetInput();
  typename Superclass::OutputImagePointer outputPtr = this->GetOutput();

  // The inputs and outputs should exist
  if (!outputPtr || !inputPtr) return;

  // Get the input's largest possible region
  InputImageRegionType inputRegion = inputPtr->GetLargestPossibleRegion();

  // Arrays to specify the output spacing and origin
  double outputSpacing[2];
  double outputOrigin[2] = {0.0,0.0};

  // Initialize the output image region
  OutputImageRegionType outputRegion;
  outputRegion.SetIndex(0,inputRegion.GetIndex(m_PixelDirectionImageAxis));
  outputRegion.SetSize(0,inputRegion.GetSize(m_PixelDirectionImageAxis));
  outputRegion.SetIndex(1,inputRegion.GetIndex(m_LineDirectionImageAxis));
  outputRegion.SetSize(1,inputRegion.GetSize(m_LineDirectionImageAxis));

  // Set the origin and spacing
  outputSpacing[0] = inputPtr->GetSpacing()[m_PixelDirectionImageAxis];
  outputSpacing[1] = inputPtr->GetSpacing()[m_LineDirectionImageAxis];

  // Set the region of the output slice
  outputPtr->SetLargestPossibleRegion(outputRegion);

  // Set the spacing and origin
  outputPtr->SetSpacing(outputSpacing);
  outputPtr->SetOrigin(outputOrigin);

  // If the slice is a vector image, then we must set the number
  // out output components appropriately
  IRISSlicerComponentHelper<TOutputImage>::SetImageComponents(
        outputPtr, inputPtr->GetNumberOfComponentsPerPixel());
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::CallCopyOutputRegionToInputRegion(InputImageRegionType &destRegion,
                                    const OutputImageRegionType &srcRegion)
{
  // Set the size of the region to 1 in the slice direction
  destRegion.SetSize(m_SliceDirectionImageAxis,1);

  // Set the index of the region in that dimension to the number of the slice
  destRegion.SetIndex(m_SliceDirectionImageAxis,m_SliceIndex);

  // Compute the bounds of the input region for the other two dimensions (for
  // the case when the output region is not equal to the largest possible
  // region (i.e., we are requesting a partial slice)

  // The size of the region does not depend of the direction of axis
  // traversal
  destRegion.SetSize(m_PixelDirectionImageAxis,srcRegion.GetSize(0));
  destRegion.SetSize(m_LineDirectionImageAxis,srcRegion.GetSize(1));

  // However, the index of the region does depend on the direction!
  if(m_PixelTraverseForward)
    {
    destRegion.SetIndex(m_PixelDirectionImageAxis,srcRegion.GetIndex(0));
    }
  else
    {
    // This case is a bit trickier.  The axis direction is reversed, so
    // range [i,...,i+s-1] in the output image corresponds to the range
    // [S-(i+s),S-(i+1)] in the input image, where i is the in-slice index,
    // S is the largest size of the input and s is the requested size of the
    // output
    destRegion.SetIndex(
      m_PixelDirectionImageAxis,
      this->GetInput()->GetLargestPossibleRegion().GetSize(m_PixelDirectionImageAxis)
      - (srcRegion.GetIndex(0) + srcRegion.GetSize(0)));
    }

  // Same as above for line index
  if(m_LineTraverseForward)
    {
    destRegion.SetIndex(m_LineDirectionImageAxis,srcRegion.GetIndex(1));
    }
  else
    {
    destRegion.SetIndex(
      m_LineDirectionImageAxis,
      this->GetInput()->GetLargestPossibleRegion().GetSize(m_LineDirectionImageAxis)
      - (srcRegion.GetIndex(1) + srcRegion.GetSize(1)));
    }
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::GenerateInputRequestedRegion()
{
  // If there is a preview input, and the pipeline of the preview input is
  // older than the main input, we don't ask the preview to generate a new
  // slice. Instead, we leave it's requested region as is, so that the
  // preview does not actually update. This results in a selective behavior,
  // where we choose the preview if it's newer than the main input, otherwise
  // we choose the normal input

  // Actually compute what the input region should be
  InputImageRegionType inputRegion;
  this->CallCopyOutputRegionToInputRegion(
        inputRegion, this->GetOutput()->GetRequestedRegion());

  // Get the main input
  InputImageType *main = const_cast<InputImageType *>(this->GetInput(0));

  // Decide if we want to use the preview input instead
  InputImageType *preview = const_cast<InputImageType *>(this->GetInput(1));

  // For a slab projection, the main input must provide the whole slab. The
  // preview input (if it is the newer one) is still sliced as a single slice,
  // see GenerateData()
  InputImageRegionType mainRegion = inputRegion;
  int half = this->GetSlabHalfWidth();
  if(half > 0 && main)
    {
    InputImageRegionType slab = inputRegion;
    slab.SetIndex(m_SliceDirectionImageAxis, m_SliceIndex - half);
    slab.SetSize(m_SliceDirectionImageAxis, 2 * half + 1);
    if(slab.Crop(main->GetLargestPossibleRegion()))
      mainRegion = slab;
    }

  if(preview)
    {
    if(m_BypassMainInput || preview->GetPipelineMTime() > main->GetMTime())
      {
      // We want the preview to be updated
      preview->SetRequestedRegion(inputRegion);
      }
    else
      {
      // Ignore the preview, prevent it from updating itself needlessly
      preview->SetRequestedRegion(preview->GetBufferedRegion());
      }

    main->SetRequestedRegion(mainRegion);
    }

  // Without a preview input the main input's requested region is left as it
  // is (the whole volume is held in memory), as in the single-slice case.
}

#include "itkImageLinearIteratorWithIndex.h"
#include "itkImageRegionConstIterator.h"
#include "itkImageConstIterator.h"
#include "itkImageFileWriter.h"

// This method is templated to allow preview input and actual input to be different
// types
template <class TInputImage, class TOutputImage, class TPreviewImage>
template <class TSourceImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::DoGenerateData(const TSourceImage *inputPtr)
{
  typedef typename TSourceImage::AccessorFunctorType AccessorFunctorType;
  typedef typename TSourceImage::AccessorType AccessorType;
  typedef typename TSourceImage::OffsetValueType OffsetType;
  typedef typename TSourceImage::InternalPixelType ComponentType;

  // The output image
  OutputImageType *outputPtr = this->GetOutput();

  // Allocate (why is this necessary?)
  this->AllocateOutputs();

  // Get the image dimensions
  typename InputImageType::SizeType szVol = inputPtr->GetBufferedRegion().GetSize();

  // Position of the slice in the buffered region. The main input buffers the
  // whole volume, but a preview input may only buffer the requested slice.
  long sliceInBuffer =
    m_SliceIndex - inputPtr->GetBufferedRegion().GetIndex(m_SliceDirectionImageAxis);

  // Bail out if slice index is out of range, e.g., when the cursor is outside
  // of this image
  if (sliceInBuffer < 0 || sliceInBuffer >= (long) szVol[m_SliceDirectionImageAxis])
  {
    typename OutputImageType::PixelType zero{};
    itk::NumericTraits<typename OutputImageType::PixelType>::SetLength(zero, outputPtr->GetNumberOfComponentsPerPixel());
    outputPtr->FillBuffer(zero);
    return;
  }

  // Set the strides in image coordinates
  Vector3i stride_image(1, szVol[0], szVol[1] * szVol[0]);

  // Scale the strides by the number of components. We can't get it from the
  // image itself since the image may be an ImageAdaptor, so we need to use
  // the pixel container's size
  long nintpix = inputPtr->GetPixelContainer()->Size();
  long nvoxels = szVol[2] * stride_image[2];
  unsigned int ncomp = static_cast<unsigned int>(nintpix/nvoxels);
  stride_image *= ncomp;

  // Determine the strides for the pixel step and line step
  int sPixel = (m_PixelTraverseForward ? 1 : -1) *
    stride_image[m_PixelDirectionImageAxis];
  int sLine = (m_LineTraverseForward ? 1 : -1) *
    stride_image[m_LineDirectionImageAxis];

  // We never take full line-strides, because as we iterate, we
  // take n pixel-strides before needing to worry about changing
  // the line. Therefore, we compute the step needed to go to the
  // start of next line after taking n pixel-strides
  int sRowOfPixels = sPixel * szVol[m_PixelDirectionImageAxis];
  int sLineDelta = sLine - sRowOfPixels;

  // Determine the first voxel that we will traverse
  Vector3i xStartVoxel;
  xStartVoxel[m_PixelDirectionImageAxis] =
    m_PixelTraverseForward ? 0 : szVol[m_PixelDirectionImageAxis] - 1;
  xStartVoxel[m_LineDirectionImageAxis] =
    m_LineTraverseForward ? 0 : szVol[m_LineDirectionImageAxis] - 1;
  xStartVoxel[m_SliceDirectionImageAxis] = sliceInBuffer;

  // Get the offset of the first voxel. As pointed out by Roman Grothausmann, the VNL
  // dot product causes overflow so we compute directly.
  size_t iStart = 0;
  for(int i = 0; i < 3; i++)
    iStart += static_cast<long>(stride_image[i]) * static_cast<long>(xStartVoxel[i]);

  // Get pointers to input and output data
  const ComponentType *pSource = inputPtr->GetBufferPointer();

  // Set up the output iterator
  typedef itk::ImageLinearIteratorWithIndex<OutputImageType> OutIterType;
  OutIterType it_out(outputPtr, outputPtr->GetBufferedRegion());

  // Get the pixel accessor functor - for unified access to voxels
  AccessorType accessor = inputPtr->GetPixelAccessor();
  AccessorFunctorType accessor_functor;
  accessor_functor.SetPixelAccessor(accessor);
  accessor_functor.SetBegin(pSource);

  // Position the source at the first component of the first voxel to traverse
  pSource += iStart;

  // Main loop: copy data from source to target
  while(!it_out.IsAtEnd())
    {
    while( !it_out.IsAtEndOfLine() )
      {
      // Use the accessor
      accessor_functor.SetBegin(pSource);
      OutputPixelType val = accessor_functor.Get(*pSource);

      // Set the pixel
      it_out.Set(val);

      // Go to next pixel
      ++it_out;
      pSource += sPixel;
      }
    it_out.NextLine();
    pSource += sLineDelta;
    }
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::GenerateData()
{
  // Here's the input and output
  const InputImageType *inputPtr = this->GetInput();

  // Decide if we want to use the preview input instead
  const PreviewImageType *preview =
      (PreviewImageType *) this->GetInputs()[1].GetPointer();

  if(preview &&
     (m_BypassMainInput || preview->GetMTime() > inputPtr->GetMTime()))
    {
    // The preview buffers only the current slice, so it is never projected
    this->DoGenerateData(preview);
    }
  else
    {
    int half = this->GetSlabHalfWidth();
    if(half > 0)
      this->DoGenerateSlabProjection(inputPtr, half);
    else
      this->DoGenerateData(inputPtr);
    }
}

// Thick-slab projection: minimum, maximum or mean over the slices
// [SliceIndex - half, SliceIndex + half] (clipped to the image). The slab is
// traversed one slice at a time, in the same pixel/line order as
// DoGenerateData, accumulating into a buffer of doubles. Reading whole slices
// in turn keeps memory access close to sequential for the axial view.
template <class TInputImage, class TOutputImage, class TPreviewImage>
template <class TSourceImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::DoGenerateSlabProjection(const TSourceImage *inputPtr, int half)
{
  typedef IRISSlabPixelTraits<OutputPixelType> Traits;

  if constexpr (!Traits::Supported)
    {
    // Pixel type that cannot be projected: show the ordinary slice
    this->DoGenerateData(inputPtr);
    }
  else
    {
    typedef typename TSourceImage::AccessorFunctorType AccessorFunctorType;
    typedef typename TSourceImage::AccessorType AccessorType;
    typedef typename TSourceImage::InternalPixelType ComponentType;

    OutputImageType *outputPtr = this->GetOutput();

    // Position of the cursor slice in the buffered region. If the cursor is
    // outside of the image, DoGenerateData fills the output with zeros
    typename InputImageType::SizeType szVol = inputPtr->GetBufferedRegion().GetSize();
    long sliceInBuffer =
      m_SliceIndex - inputPtr->GetBufferedRegion().GetIndex(m_SliceDirectionImageAxis);
    long nSlices = (long) szVol[m_SliceDirectionImageAxis];
    if (sliceInBuffer < 0 || sliceInBuffer >= nSlices)
      {
      this->DoGenerateData(inputPtr);
      return;
      }

    // The slab, clipped to the buffered region
    long kFirst = std::max(sliceInBuffer - half, 0L);
    long kLast = std::min(sliceInBuffer + half, nSlices - 1);

    this->AllocateOutputs();

    // Pixels and lines in the slice; these must match the output buffer
    long nPix = (long) szVol[m_PixelDirectionImageAxis];
    long nLines = (long) szVol[m_LineDirectionImageAxis];
    size_t nOut = outputPtr->GetBufferedRegion().GetNumberOfPixels();
    if ((size_t)(nPix * nLines) != nOut)
      {
      this->DoGenerateData(inputPtr);
      return;
      }

    // Strides in the source buffer, as in DoGenerateData
    Vector3i stride_image(1, szVol[0], szVol[1] * szVol[0]);
    long nintpix = inputPtr->GetPixelContainer()->Size();
    long nvoxels = szVol[2] * stride_image[2];
    unsigned int ncomp_in = static_cast<unsigned int>(nintpix/nvoxels);
    stride_image *= ncomp_in;

    long sPixel = (m_PixelTraverseForward ? 1 : -1) *
      (long) stride_image[m_PixelDirectionImageAxis];
    long sLine = (m_LineTraverseForward ? 1 : -1) *
      (long) stride_image[m_LineDirectionImageAxis];
    long sLineDelta = sLine - sPixel * nPix;

    Vector3i xStartVoxel;
    xStartVoxel[m_PixelDirectionImageAxis] = m_PixelTraverseForward ? 0 : nPix - 1;
    xStartVoxel[m_LineDirectionImageAxis] = m_LineTraverseForward ? 0 : nLines - 1;

    // Number of components in the output pixel (1 for scalar images)
    unsigned int nc = std::max(outputPtr->GetNumberOfComponentsPerPixel(), 1u);

    // Accumulator per output pixel and component
    double init = 0.0;
    if (m_ProjectionMode == SLICE_PROJECTION_MIN)
      init = std::numeric_limits<double>::infinity();
    else if (m_ProjectionMode == SLICE_PROJECTION_MAX)
      init = -std::numeric_limits<double>::infinity();
    std::vector<double> acc(nOut * nc, init);

    AccessorType accessor = inputPtr->GetPixelAccessor();
    AccessorFunctorType accessor_functor;
    accessor_functor.SetPixelAccessor(accessor);

    const ComponentType *pBuffer = inputPtr->GetBufferPointer();
    for (long k = kFirst; k <= kLast; k++)
      {
      xStartVoxel[m_SliceDirectionImageAxis] = k;
      size_t iStart = 0;
      for(int d = 0; d < 3; d++)
        iStart += static_cast<long>(stride_image[d]) * static_cast<long>(xStartVoxel[d]);

      const ComponentType *pSource = pBuffer + iStart;
      double *pAcc = acc.data();
      for (long line = 0; line < nLines; line++)
        {
        for (long pix = 0; pix < nPix; pix++)
          {
          accessor_functor.SetBegin(pSource);
          auto val = accessor_functor.Get(*pSource);
          for (unsigned int c = 0; c < nc; c++, pAcc++)
            {
            double x = Traits::Get(val, c);
            switch (m_ProjectionMode)
              {
              case SLICE_PROJECTION_MIN: if (x < *pAcc) *pAcc = x; break;
              case SLICE_PROJECTION_MAX: if (x > *pAcc) *pAcc = x; break;
              default: *pAcc += x; break;
              }
            }
          pSource += sPixel;
          }
        pSource += sLineDelta;
        }
      }

    // Mean: divide by the number of slices actually in the slab
    double scale = (m_ProjectionMode == SLICE_PROJECTION_MEAN) ? 1.0 / (kLast - kFirst + 1) : 1.0;

    // Write the output in the same order as it was accumulated
    typedef itk::ImageLinearIteratorWithIndex<OutputImageType> OutIterType;
    OutIterType it_out(outputPtr, outputPtr->GetBufferedRegion());
    OutputPixelType pixel;
    Traits::Make(pixel, nc);
    const double *pRes = acc.data();
    while(!it_out.IsAtEnd())
      {
      while( !it_out.IsAtEndOfLine() )
        {
        for (unsigned int c = 0; c < nc; c++)
          Traits::Set(pixel, c, (*pRes++) * scale);
        it_out.Set(pixel);
        ++it_out;
        }
      it_out.NextLine();
      }
    }
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::PrintSelf(std::ostream &os, itk::Indent indent) const
{
  Superclass::PrintSelf(os, indent);

  os << indent << "Slice Image Axis: " << m_SliceDirectionImageAxis << std::endl;
  os << indent << "Slice Index: " << m_SliceIndex << std::endl;
  os << indent << "Line Image Axis:  " << m_LineDirectionImageAxis << std::endl;
  os << indent << "Lines Traversed Forward: " << m_LineTraverseForward << std::endl;
  os << indent << "Pixel Image Axis: " << m_PixelDirectionImageAxis << std::endl;
  os << indent << "Pixels Traversed Forward: " << m_PixelTraverseForward << std::endl;
  os << indent << "Projection Mode: " << SliceProjectionModeName(m_ProjectionMode) << std::endl;
  os << indent << "Slab Thickness (mm): " << m_SlabThickness << std::endl;
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
void
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::SetPreviewInput(PreviewImageType *input)
{
  this->SetNthInput(1, input);
}

template <class TInputImage, class TOutputImage, class TPreviewImage>
typename IRISSlicer<TInputImage, TOutputImage,TPreviewImage>::PreviewImageType *
IRISSlicer<TInputImage, TOutputImage, TPreviewImage>
::GetPreviewInput()
{
  return static_cast<PreviewImageType *>(itk::ProcessObject::GetInput(1));
}
