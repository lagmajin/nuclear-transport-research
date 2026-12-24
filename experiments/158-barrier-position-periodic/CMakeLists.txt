add_executable(exp158-barrier-position-periodic src/main.cpp)
target_compile_features(exp158-barrier-position-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp158-barrier-position-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp158-barrier-position-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
