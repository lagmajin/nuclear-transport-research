add_executable(exp170-timing-h1m src/main.cpp)
target_compile_features(exp170-timing-h1m PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp170-timing-h1m PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp170-timing-h1m PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
