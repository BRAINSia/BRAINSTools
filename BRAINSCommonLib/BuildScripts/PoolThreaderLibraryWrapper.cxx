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

#include <cctype>
#include <cstdlib>
#include <iostream>
#include <string>

#if defined(_WIN32) && !defined(MODULE_STATIC)
#  define MODULE_IMPORT __declspec(dllimport)
#else
#  define MODULE_IMPORT
#endif

extern "C" MODULE_IMPORT int
ModuleEntryPoint(int, char *[]);

namespace
{
constexpr char threaderVariable[] = "ITK_GLOBAL_DEFAULT_THREADER";

// ITK 5's TBB threader makes one task per voxel or element, which is several times slower than Pool.
void
PreferPoolThreader()
{
  const char * const value = std::getenv(threaderVariable);
  std::string        requested = value ? value : "";
  for (char & c : requested)
  {
    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
  }
  if (requested == "PLATFORM" || requested == "POOL" || requested == "TBB")
  {
    return;
  }
  if (!requested.empty())
  {
    std::cerr << "WARNING: " << threaderVariable << "=" << value << " is not Platform, Pool, or TBB; using Pool."
              << std::endl;
  }
  else if (std::getenv("ITK_USE_THREADPOOL"))
  {
    return;
  }
#ifdef _WIN32
  _putenv_s(threaderVariable, "Pool");
#else
  setenv(threaderVariable, "Pool", 1);
#endif
}
} // namespace

int
main(int argc, char ** argv)
{
  PreferPoolThreader();
  return ModuleEntryPoint(argc, argv);
}
