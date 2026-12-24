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
/// \file BRAINSDefaceGTest.cxx
/// \brief The deface mask covers both eyes, and the face is not recoverable from the output.

#include "ModuleEntryPointTestUtils.h"
#include "Slicer3LandmarkIO.h"

#include <gtest/gtest.h>
#include <algorithm>
#include <cstdlib>
#include <string>

namespace
{
using MaskType = itk::Image<unsigned char, 3>;
using OutputType = itk::Image<unsigned short, 3>;
using PointType = itk::Point<double, 3>;

const std::string OutputDirectory = BRAINSDEFACE_TEST_DIR;

std::string
WriteLandmarks(const std::string & name, const PointType & rightEye, const PointType & leftEye)
{
  LandmarksMapType landmarks;
  landmarks["AC"] = itk::MakePoint(0.0, 0.0, 0.0);
  landmarks["PC"] = itk::MakePoint(0.0, 27.0, 0.0);
  landmarks["RE"] = rightEye;
  landmarks["LE"] = leftEye;
  const std::string fileName = OutputDirectory + "/" + name + ".fcsv";
  WriteITKtoSlicer3Lmk(fileName, landmarks);
  return fileName;
}

MaskType::Pointer
GenerateMask(const std::string & name, const PointType & rightEye, const PointType & leftEye)
{
  const std::string volume = OutputDirectory + "/" + name + "_input.nrrd";
  const std::string mask = OutputDirectory + "/" + name + "_mask.nrrd";
  itk::WriteImage(BRAINSToolsTest::MakeCenteredCube<short>(64, 4.0, [](const auto &) { return 100; }), volume);
  EXPECT_EQ(BRAINSToolsTest::RunModule({ "BRAINSDeface",
                                         "--inputLandmarks",
                                         WriteLandmarks(name, rightEye, leftEye),
                                         "--inputVolume",
                                         volume,
                                         "--outputDirectory",
                                         OutputDirectory,
                                         "--outputMask",
                                         mask,
                                         "--noMaskApplication" }),
            EXIT_SUCCESS);
  return itk::ReadImage<MaskType>(mask);
}

// The tool treats an eye as a 9 mm sphere; check the box that encloses it.
void
ExpectEyeIsMasked(const MaskType * mask, const PointType & eye, const char * label)
{
  constexpr double reach = 8.0;
  for (const double x : { -reach, 0.0, reach })
  {
    for (const double y : { -reach, 0.0, reach })
    {
      for (const double z : { -reach, 0.0, reach })
      {
        const PointType point = eye + itk::MakeVector(x, y, z);
        EXPECT_NE(mask->GetPixel(mask->TransformPhysicalPointToIndex(point)), 0)
          << label << " eye is exposed at offset " << x << ", " << y << ", " << z;
      }
    }
  }
}

struct DefacedRange
{
  int faceSpread;
  int brainSpread;
};

// A one-voxel checkerboard stands in for facial detail; the low-x half is face, the high-x half is brain.
DefacedRange
DefaceCheckerboard(const std::string & mode)
{
  constexpr itk::IndexValueType size = 48;
  const std::string             volumeName = "checkerboard_" + mode + ".nrrd";
  const std::string             inputDirectory = OutputDirectory + "/input";
  const std::string             mask = OutputDirectory + "/half_mask_" + mode + ".nrrd";
  itksys::SystemTools::MakeDirectory(inputDirectory);
  itk::WriteImage(BRAINSToolsTest::MakeCenteredCube<short>(
                    size, 1.0, [](const auto & i) { return (i[0] + i[1] + i[2]) % 2 == 0 ? 100 : 200; }),
                  inputDirectory + "/" + volumeName);
  itk::WriteImage(
    BRAINSToolsTest::MakeCenteredCube<unsigned char>(size, 1.0, [](const auto & i) { return i[0] < size / 2 ? 1 : 0; }),
    mask);

  EXPECT_EQ(BRAINSToolsTest::RunModule(
              { "BRAINSDeface",
                "--inputLandmarks",
                WriteLandmarks(mode, itk::MakePoint(-32., -60., -30.), itk::MakePoint(32., -60., -30.)),
                "--inputVolume",
                inputDirectory + "/" + volumeName,
                "--inputMask",
                mask,
                "--defaceMode",
                mode,
                "--outputDirectory",
                OutputDirectory }),
            EXIT_SUCCESS);

  const auto output = itk::ReadImage<OutputType>(OutputDirectory + "/" + volumeName);
  // Values within 6 voxels of the boundary are blended on purpose.
  const auto spread = [&output](const itk::IndexValueType first, const itk::IndexValueType last) {
    int low = itk::NumericTraits<int>::max();
    int high = itk::NumericTraits<int>::NonpositiveMin();
    for (itk::ImageRegionIteratorWithIndex<OutputType> it(output, output->GetBufferedRegion()); !it.IsAtEnd(); ++it)
    {
      const auto index = it.GetIndex();
      if (index[0] >= first && index[0] < last && index[1] >= 6 && index[1] < size - 6 && index[2] >= 6 &&
          index[2] < size - 6)
      {
        low = std::min<int>(low, it.Get());
        high = std::max<int>(high, it.Get());
      }
    }
    return high - low;
  };
  return { spread(6, size / 2 - 6), spread(size / 2 + 6, size - 6) };
}
} // namespace

TEST(BRAINSDeface, MaskCoversLevelEyesAndSparesTheBrain)
{
  const PointType rightEye = itk::MakePoint(-32.0, -60.0, -30.0);
  const PointType leftEye = itk::MakePoint(32.0, -60.0, -30.0);
  const auto      mask = GenerateMask("level_eyes", rightEye, leftEye);
  ExpectEyeIsMasked(mask, rightEye, "right");
  ExpectEyeIsMasked(mask, leftEye, "left");
  EXPECT_EQ(mask->GetPixel(mask->TransformPhysicalPointToIndex(itk::MakePoint(0.0, 0.0, 0.0))), 0);
  EXPECT_EQ(mask->GetPixel(mask->TransformPhysicalPointToIndex(itk::MakePoint(0.0, 27.0, 40.0))), 0);
}

TEST(BRAINSDeface, MaskCoversTheHigherLeftEye)
{
  const PointType rightEye = itk::MakePoint(-32.0, -60.0, -30.0);
  const PointType leftEye = itk::MakePoint(32.0, -55.0, -24.0);
  const auto      mask = GenerateMask("higher_left_eye", rightEye, leftEye);
  ExpectEyeIsMasked(mask, rightEye, "right");
  ExpectEyeIsMasked(mask, leftEye, "left");
}

TEST(BRAINSDeface, MaskCoversTheHigherRightEye)
{
  const PointType rightEye = itk::MakePoint(-32.0, -55.0, -24.0);
  const PointType leftEye = itk::MakePoint(32.0, -60.0, -30.0);
  const auto      mask = GenerateMask("higher_right_eye", rightEye, leftEye);
  ExpectEyeIsMasked(mask, rightEye, "right");
  ExpectEyeIsMasked(mask, leftEye, "left");
}

TEST(BRAINSDeface, ZeroModeRemovesFacialDetail)
{
  const auto range = DefaceCheckerboard("zero");
  EXPECT_EQ(range.faceSpread, 0);
  EXPECT_GT(range.brainSpread, 80);
}

TEST(BRAINSDeface, BlurModeRemovesFacialDetail)
{
  const auto range = DefaceCheckerboard("blur");
  EXPECT_LE(range.faceSpread, 5);
  EXPECT_GT(range.brainSpread, 80);
}

// Without an input volume or a mask, nothing defines the face, so the passive volume must not be written.
TEST(BRAINSDeface, PassiveVolumeAloneIsRejected)
{
  const std::string inputDirectory = OutputDirectory + "/input";
  itksys::SystemTools::MakeDirectory(inputDirectory);
  const std::string volumeName = "passive_only.nrrd";
  itk::WriteImage(BRAINSToolsTest::MakeCenteredCube<short>(32, 4.0, [](const auto & i) { return i[0]; }),
                  inputDirectory + "/" + volumeName);
  itksys::SystemTools::RemoveFile(OutputDirectory + "/" + volumeName);
  EXPECT_EQ(BRAINSToolsTest::RunModule(
              { "BRAINSDeface",
                "--inputLandmarks",
                WriteLandmarks("passive_only", itk::MakePoint(-32.0, -60.0, -30.0), itk::MakePoint(32.0, -60.0, -30.0)),
                "--passiveVolume",
                inputDirectory + "/" + volumeName,
                "--outputDirectory",
                OutputDirectory }),
            EXIT_FAILURE);
  EXPECT_FALSE(itksys::SystemTools::FileExists(OutputDirectory + "/" + volumeName));
}
