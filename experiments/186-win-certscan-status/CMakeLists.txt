add_executable(exp186-win-certscan-status src/main.cpp)
target_compile_features(exp186-win-certscan-status PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp186-win-certscan-status PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp186-win-certscan-status PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
