add_executable(exp195-reject-failclosed-mc src/main.cpp)
target_compile_features(exp195-reject-failclosed-mc PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp195-reject-failclosed-mc PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp195-reject-failclosed-mc PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
