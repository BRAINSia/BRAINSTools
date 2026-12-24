/*=========================================================================
 *
 *  Copyright SINAPSE: Scalable Informatics for Neuroscience, Processing and Software Engineering
 *            The University of Iowa
 *
 *  Licensed under the Apache License, Version 2.0 (the "License");
 *  you may not use this file except in compliance with the License.
 *  You may obtain a copy of the License at
 *
 *         http://www.apache.org/licenses/LICENSE-2.0.txt
 *
 *  Unless required by applicable law or agreed to in writing, software
 *  distributed under the License is distributed on an "AS IS" BASIS,
 *  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 *  See the License for the specific language governing permissions and
 *  limitations under the License.
 *
 *=========================================================================*/
/// \file ModuleEntryPointTestUtils.h
/// \brief Runs a SEM command-line tool in process, on small synthetic images.
#ifndef ModuleEntryPointTestUtils_h
#define ModuleEntryPointTestUtils_h

#include "itkImage.h"
#include "itkImageFileReader.h"
#include "itkImageFileWriter.h"
#include "itkImageRegionIteratorWithIndex.h"

#include <string>
#include <vector>

extern "C" int
ModuleEntryPoint(int, char *[]);

namespace BRAINSToolsTest
{
inline int
RunModule(std::vector<std::string> args)
{
  std::vector<char *> argv;
  argv.reserve(args.size() + 1);
  for (auto & a : args)
  {
    argv.push_back(a.data());
  }
  argv.push_back(nullptr);
  return ModuleEntryPoint(static_cast<int>(args.size()), argv.data());
}

/// Cubic image centered on the physical origin; valueAt maps an index to a pixel value.
template <typename TPixel, typename TFunction>
typename itk::Image<TPixel, 3>::Pointer
MakeCenteredCube(const itk::SizeValueType size, const double spacing, const TFunction & valueAt)
{
  using ImageType = itk::Image<TPixel, 3>;
  const auto image = ImageType::New();
  image->SetRegions(ImageType::SizeType::Filled(size));
  image->SetSpacing(itk::MakeFilled<typename ImageType::SpacingType>(spacing));
  image->SetOrigin(itk::MakeFilled<typename ImageType::PointType>(-0.5 * spacing * static_cast<double>(size)));
  image->Allocate();
  for (itk::ImageRegionIteratorWithIndex<ImageType> it(image, image->GetBufferedRegion()); !it.IsAtEnd(); ++it)
  {
    it.Set(static_cast<TPixel>(valueAt(it.GetIndex())));
  }
  return image;
}
} // namespace BRAINSToolsTest

#endif // ModuleEntryPointTestUtils_h
