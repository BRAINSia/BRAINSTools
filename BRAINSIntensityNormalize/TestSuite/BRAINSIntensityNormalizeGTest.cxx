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
/// \file BRAINSIntensityNormalizeGTest.cxx
/// \brief Percentiles of a linear ramp land on the requested output intensities.

#include "ModuleEntryPointTestUtils.h"

#include <gtest/gtest.h>
#include <cstdlib>
#include <string>
#include <vector>

namespace
{
const std::string OutputDirectory = BRAINSINTENSITYNORMALIZE_TEST_DIR;

int
Normalize(const std::string & outputFile, const std::vector<std::string> & extraArguments)
{
  const std::string input = outputFile + "_input.nrrd"; // CTest runs the test cases concurrently
  itk::WriteImage(
    BRAINSToolsTest::MakeCenteredCube<float>(10, 1.0, [](const auto & i) { return i[0] + 10 * i[1] + 100 * i[2]; }),
    input);
  std::vector<std::string> args{ "BRAINSIntensityNormalize",
                                 "--inputVolume",
                                 input,
                                 "--outputVolume",
                                 outputFile,
                                 "--lowerOutputIntensity",
                                 "0",
                                 "--upperOutputIntensity",
                                 "200" };
  args.insert(args.end(), extraArguments.begin(), extraArguments.end());
  return BRAINSToolsTest::RunModule(args);
}

// The ramp holds each value 0..999 once, so value v sits at index (v % 10, v / 10 % 10, v / 100).
int
OutputForRampValue(const itk::Image<unsigned short, 3> * image, const int v)
{
  return image->GetPixel(itk::MakeIndex(v % 10, v / 10 % 10, v / 100));
}
} // namespace

TEST(BRAINSIntensityNormalize, AbsoluteScalingMapsPercentilesToTheOutputRange)
{
  const std::string output = OutputDirectory + "/ramp_absolute.nrrd";
  ASSERT_EQ(Normalize(output, { "--lowerPercentile", "0.1", "--upperPercentile", "0.9", "--no_relative" }),
            EXIT_SUCCESS);
  const auto image = itk::ReadImage<itk::Image<unsigned short, 3>>(output);
  EXPECT_EQ(OutputForRampValue(image, 0), 0);
  EXPECT_NEAR(OutputForRampValue(image, 100), 0, 1);
  EXPECT_NEAR(OutputForRampValue(image, 300), 50, 1);
  EXPECT_NEAR(OutputForRampValue(image, 500), 100, 1);
  EXPECT_NEAR(OutputForRampValue(image, 900), 200, 1);
  EXPECT_EQ(OutputForRampValue(image, 999), 200);
}

TEST(BRAINSIntensityNormalize, RelativeScalingKeepsThePercentilePositions)
{
  const std::string output = OutputDirectory + "/ramp_relative.nrrd";
  ASSERT_EQ(Normalize(output, { "--lowerPercentile", "0.1", "--upperPercentile", "0.9" }), EXIT_SUCCESS);
  const auto image = itk::ReadImage<itk::Image<unsigned short, 3>>(output);
  EXPECT_NEAR(OutputForRampValue(image, 100), 20, 1);
  EXPECT_NEAR(OutputForRampValue(image, 500), 100, 1);
  EXPECT_NEAR(OutputForRampValue(image, 900), 180, 1);
}

TEST(BRAINSIntensityNormalize, RejectsReversedPercentiles)
{
  EXPECT_EQ(Normalize(OutputDirectory + "/unused.nrrd", { "--lowerPercentile", "0.9", "--upperPercentile", "0.1" }),
            EXIT_FAILURE);
}
