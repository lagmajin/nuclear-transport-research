add_executable(exp161-source-y4-periodic src/main.cpp)
target_compile_features(exp161-source-y4-periodic PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp161-source-y4-periodic PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp161-source-y4-periodic PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
