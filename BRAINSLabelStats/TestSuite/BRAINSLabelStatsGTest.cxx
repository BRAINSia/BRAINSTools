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
/// \file BRAINSLabelStatsGTest.cxx
/// \brief Per-label statistics and label names match a volume with known contents.

#include "ModuleEntryPointTestUtils.h"

#include <gtest/gtest.h>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace
{
const std::string OutputDirectory = BRAINSLABELSTATS_TEST_DIR;

// CTest runs the test cases as concurrent processes, so each needs its own files.
std::string
TestFile(const std::string & suffix)
{
  return OutputDirectory + "/" + testing::UnitTest::GetInstance()->current_test_info()->name() + suffix;
}

std::string
ImageFile()
{
  return TestFile("_image.nrrd");
}

std::string
LabelFile()
{
  return TestFile("_labels.nrrd");
}

// Label 1 holds the value 10; label 2 holds 20 and 40 in equal parts.
void
WriteVolumes()
{
  itk::WriteImage(BRAINSToolsTest::MakeCenteredCube<float>(
                    8, 1.0, [](const auto & i) { return i[0] < 4 ? 10 : (i[1] < 4 ? 20 : 40); }),
                  ImageFile());
  itk::WriteImage(BRAINSToolsTest::MakeCenteredCube<short>(8, 1.0, [](const auto & i) { return i[0] < 4 ? 1 : 2; }),
                  LabelFile());
}

// Runs the tool and returns the row of each label, keyed by the label column.
std::map<std::string, std::vector<std::string>>
RunLabelStats(const std::vector<std::string> & extraArguments)
{
  WriteVolumes();
  std::vector<std::string> args{ "BRAINSLabelStats", "--imageVolume", ImageFile(), "--labelVolume", LabelFile() };
  args.insert(args.end(), extraArguments.begin(), extraArguments.end());
  testing::internal::CaptureStdout();
  const int         status = BRAINSToolsTest::RunModule(args);
  const std::string output = testing::internal::GetCapturedStdout();
  EXPECT_EQ(status, EXIT_SUCCESS) << output;

  std::map<std::string, std::vector<std::string>> rows;
  std::istringstream                              lines(output);
  for (std::string line; std::getline(lines, line);)
  {
    std::vector<std::string> cells;
    std::istringstream       fields(line);
    for (std::string cell; std::getline(fields, cell, ',');)
    {
      cell.erase(0, cell.find_first_not_of(' '));
      cells.push_back(cell);
    }
    if (cells.size() == 10)
    {
      rows[cells[1]] = cells;
    }
  }
  return rows;
}
} // namespace

// Columns: Name, label, min, max, median, mean, stddev, var, sum, count
TEST(BRAINSLabelStats, ReportsStatisticsPerLabel)
{
  const auto rows = RunLabelStats({});
  ASSERT_EQ(rows.count("1"), 1U);
  ASSERT_EQ(rows.count("2"), 1U);

  const auto & one = rows.at("1");
  EXPECT_DOUBLE_EQ(std::stod(one[2]), 10.0);
  EXPECT_DOUBLE_EQ(std::stod(one[3]), 10.0);
  EXPECT_NEAR(std::stod(one[4]), 10.0, 0.01);
  EXPECT_DOUBLE_EQ(std::stod(one[5]), 10.0);
  EXPECT_NEAR(std::stod(one[7]), 0.0, 1e-9);
  EXPECT_DOUBLE_EQ(std::stod(one[8]), 2560.0);
  EXPECT_EQ(one[9], "256");

  const auto & two = rows.at("2");
  EXPECT_DOUBLE_EQ(std::stod(two[2]), 20.0);
  EXPECT_DOUBLE_EQ(std::stod(two[3]), 40.0);
  EXPECT_DOUBLE_EQ(std::stod(two[5]), 30.0);
  EXPECT_NEAR(std::stod(two[7]), 100.0 * 256.0 / 255.0, 0.01);
  EXPECT_DOUBLE_EQ(std::stod(two[8]), 7680.0);
  EXPECT_EQ(two[9], "256");
}

TEST(BRAINSLabelStats, ReadsLabelNamesFromAntsFile)
{
  const std::string names = OutputDirectory + "/ants_labels.txt";
  std::ofstream(names) << "1 255 0 0 1 1 1 \"Left Caudate\"\n2 0 255 0 1 1 1 \"Right Caudate\"\n";
  const auto rows = RunLabelStats({ "--labelFileType", "ants", "--labelNameFile", names });
  ASSERT_EQ(rows.size(), 2U + 1U); // two labels and the header
  EXPECT_EQ(rows.at("1")[0], "Left Caudate");
  EXPECT_EQ(rows.at("2")[0], "Right Caudate");
}

TEST(BRAINSLabelStats, ReadsLabelNamesFromFslXml)
{
  const std::string names = OutputDirectory + "/fsl_labels.xml";
  std::ofstream(names) << "<?xml version=\"1.0\"?>\n<atlas><data><label index=\"1\">Left Caudate</label>"
                          "<label index=\"2\">Right Caudate</label></data></atlas>\n";
  const auto rows = RunLabelStats({ "--labelFileType", "fslxml", "--labelNameFile", names });
  ASSERT_EQ(rows.size(), 2U + 1U);
  EXPECT_EQ(rows.at("1")[0], "Left Caudate");
  EXPECT_EQ(rows.at("2")[0], "Right Caudate");
}

TEST(BRAINSLabelStats, RequiresBothVolumes)
{
  WriteVolumes();
  EXPECT_EQ(BRAINSToolsTest::RunModule({ "BRAINSLabelStats", "--imageVolume", ImageFile() }), EXIT_FAILURE);
  EXPECT_EQ(BRAINSToolsTest::RunModule({ "BRAINSLabelStats", "--labelVolume", LabelFile() }), EXIT_FAILURE);
}
