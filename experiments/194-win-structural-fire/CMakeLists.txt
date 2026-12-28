add_executable(exp194-win-structural-fire src/main.cpp)
target_compile_features(exp194-win-structural-fire PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp194-win-structural-fire PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp194-win-structural-fire PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
