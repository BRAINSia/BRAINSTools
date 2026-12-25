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
/// \file ConvertInputVolumeVectorGTest.cxx
/// \brief Each input of convertInputVolumeVectorToNrrdOrNifti keeps its own converted file.

#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "itkImageFileReader.h"
#include "itkImageFileWriter.h"
#include "itkMetaDataObject.h"
#include "itkVectorImage.h"
#include "itksys/SystemTools.hxx"
#include "DWIConvertLib.h"

namespace
{
void
WriteConstantDWI(const std::string & fileName, const short value)
{
  using ImageType = itk::VectorImage<short, 3>;
  auto image = ImageType::New();
  image->SetVectorLength(2);
  image->SetRegions(ImageType::SizeType::Filled(4));
  image->Allocate();
  ImageType::PixelType pixel(2);
  pixel.Fill(value);
  image->FillBuffer(pixel);

  itk::MetaDataDictionary &              dictionary = image->GetMetaDataDictionary();
  const std::vector<std::vector<double>> identityFrame{ { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
  itk::EncapsulateMetaData(dictionary, "NRRD_measurement frame", identityFrame);
  itk::EncapsulateMetaData<std::string>(dictionary, "modality", "DWMRI");
  itk::EncapsulateMetaData<std::string>(dictionary, "DWMRI_b-value", "1000");
  itk::EncapsulateMetaData<std::string>(dictionary, "DWMRI_gradient_0000", "0 0 0");
  itk::EncapsulateMetaData<std::string>(dictionary, "DWMRI_gradient_0001", "1 0 0");
  itk::WriteImage(image, fileName);
}

short
FirstVoxel(const std::string & fileName)
{
  using ImageType = itk::Image<short, 4>;
  return itk::ReadImage<ImageType>(fileName)->GetPixel(ImageType::IndexType::Filled(0));
}

class ConvertInputVolumeVector : public ::testing::Test
{
protected:
  void
  SetUp() override
  {
    m_OriginalDirectory = itksys::SystemTools::GetCurrentWorkingDirectory();
    m_Directory = std::string(::testing::TempDir()) + "ConvertInputVolumeVectorGTest_" +
                  ::testing::UnitTest::GetInstance()->current_test_info()->name();
    itksys::SystemTools::RemoveADirectory(m_Directory);
    ASSERT_TRUE(itksys::SystemTools::MakeDirectory(m_Directory + "/run1"));
    ASSERT_TRUE(itksys::SystemTools::MakeDirectory(m_Directory + "/run2"));
    ASSERT_TRUE(itksys::SystemTools::ChangeDirectory(m_Directory));
  }

  void
  TearDown() override
  {
    itksys::SystemTools::ChangeDirectory(m_OriginalDirectory);
    itksys::SystemTools::RemoveADirectory(m_Directory);
  }

  std::string m_OriginalDirectory;
  std::string m_Directory;
};
} // namespace

TEST_F(ConvertInputVolumeVector, SameNamedInputsKeepTheirOwnData)
{
  WriteConstantDWI("run1/DTI.nrrd", 11);
  WriteConstantDWI("run2/DTI.nrrd", 22);

  std::vector<std::string> converted;
  ASSERT_TRUE(convertInputVolumeVectorToNrrdOrNifti("FSL", { "run1/DTI.nrrd", "run2/DTI.nrrd" }, converted));
  ASSERT_EQ(converted.size(), 2U);
  EXPECT_EQ(FirstVoxel(converted[0]), 11);
  EXPECT_EQ(FirstVoxel(converted[1]), 22);
}

TEST_F(ConvertInputVolumeVector, NamesDifferingOnlyInCaseKeepTheirOwnData)
{
  WriteConstantDWI("run1/DTI.nrrd", 11);
  WriteConstantDWI("run2/dti.nrrd", 22);

  std::vector<std::string> converted;
  ASSERT_TRUE(convertInputVolumeVectorToNrrdOrNifti("FSL", { "run1/DTI.nrrd", "run2/dti.nrrd" }, converted));
  ASSERT_EQ(converted.size(), 2U);
  EXPECT_EQ(FirstVoxel(converted[0]), 11);
  EXPECT_EQ(FirstVoxel(converted[1]), 22);
}

TEST_F(ConvertInputVolumeVector, RepeatedInputIsConvertedOnce)
{
  WriteConstantDWI("run1/DTI.nrrd", 11);

  std::vector<std::string> converted;
  ASSERT_TRUE(convertInputVolumeVectorToNrrdOrNifti("FSL", { "run1/DTI.nrrd", "run1/DTI.nrrd" }, converted));
  EXPECT_EQ(converted, (std::vector<std::string>{ "DTI_convert.nii", "DTI_convert.nii" }));
}
