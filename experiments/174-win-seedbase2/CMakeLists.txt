add_executable(exp174-win-seedbase2 src/main.cpp)
target_compile_features(exp174-win-seedbase2 PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp174-win-seedbase2 PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp174-win-seedbase2 PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
