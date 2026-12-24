add_executable(exp159-lognormal-h10m src/main.cpp)
target_compile_features(exp159-lognormal-h10m PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp159-lognormal-h10m PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp159-lognormal-h10m PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
