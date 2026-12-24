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
/// \file BRAINSLandmarkInitializerGTest.cxx
/// \brief Each transform type maps the fixed landmarks onto moving landmarks it can represent exactly.

#include "ModuleEntryPointTestUtils.h"
#include "GenericTransformImage.h"
#include "Slicer3LandmarkIO.h"
#include "itkSimilarity3DTransform.h"

#include <gtest/gtest.h>
#include <cstdlib>
#include <string>

namespace
{
const std::string OutputDirectory = BRAINSLANDMARKINITIALIZER_TEST_DIR;

LandmarksMapType
FixedLandmarks()
{
  LandmarksMapType landmarks;
  landmarks["AC"] = itk::MakePoint(0.0, 0.0, 0.0);
  landmarks["PC"] = itk::MakePoint(0.0, 27.0, 1.0);
  landmarks["LE"] = itk::MakePoint(32.0, -60.0, -30.0);
  landmarks["RE"] = itk::MakePoint(-31.0, -58.0, -28.0);
  landmarks["VN4"] = itk::MakePoint(1.0, 35.0, -32.0);
  return landmarks;
}

void
ExpectLandmarksAreMapped(const std::string & transformType, const double scale)
{
  const auto truth = itk::Similarity3DTransform<double>::New();
  truth->SetRotation(itk::MakeVector(0.2, 0.5, 1.0), 0.3);
  truth->SetScale(scale);
  truth->SetTranslation(itk::MakeVector(12.0, -7.0, 5.0));

  const LandmarksMapType fixed = FixedLandmarks();
  LandmarksMapType       moving;
  for (const auto & [name, point] : fixed)
  {
    moving[name] = truth->TransformPoint(point);
  }
  const std::string prefix = OutputDirectory + "/" + transformType;
  WriteITKtoSlicer3Lmk(prefix + "_fixed.fcsv", fixed);
  WriteITKtoSlicer3Lmk(prefix + "_moving.fcsv", moving);

  ASSERT_EQ(BRAINSToolsTest::RunModule({ "BRAINSLandmarkInitializer",
                                         "--inputFixedLandmarkFilename",
                                         prefix + "_fixed.fcsv",
                                         "--inputMovingLandmarkFilename",
                                         prefix + "_moving.fcsv",
                                         "--outputTransformType",
                                         transformType,
                                         "--outputTransformFilename",
                                         prefix + ".h5" }),
            EXIT_SUCCESS);

  const auto result = itk::ReadTransformFromDisk(prefix + ".h5");
  ASSERT_TRUE(result.IsNotNull());
  EXPECT_NE(result->GetTransformTypeAsString().find(transformType), std::string::npos);
  for (const auto & [name, point] : fixed)
  {
    EXPECT_LT(result->TransformPoint(point).EuclideanDistanceTo(moving[name]), 1e-3) << transformType << " " << name;
  }
}
} // namespace

TEST(BRAINSLandmarkInitializer, RigidMapsLandmarks) { ExpectLandmarksAreMapped("VersorRigid3DTransform", 1.0); }

TEST(BRAINSLandmarkInitializer, AffineMapsLandmarks) { ExpectLandmarksAreMapped("AffineTransform", 1.2); }
