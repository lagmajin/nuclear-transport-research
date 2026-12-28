add_executable(exp193-win-rr-activity src/main.cpp)
target_compile_features(exp193-win-rr-activity PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp193-win-rr-activity PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp193-win-rr-activity PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
