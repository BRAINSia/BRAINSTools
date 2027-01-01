# Oldest oneTBB that BRAINSTools accepts, shared by the SuperBuild and the inner build.
if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|i[3-6]86)$")
  set(BRAINSTools_TBB_MINIMUM_VERSION 2021.3.0)
else()
  # Older schedulers can lose a wakeup and hang on weakly ordered CPUs such as arm64 (oneTBB#2136).
  set(BRAINSTools_TBB_MINIMUM_VERSION 2023.3.0)
endif()
