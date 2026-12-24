add_executable(exp156-strong-barrier-periodic src/main.cpp)
target_compile_features(exp156-strong-barrier-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp156-strong-barrier-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp156-strong-barrier-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
