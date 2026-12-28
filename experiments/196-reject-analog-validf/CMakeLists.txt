add_executable(exp196-reject-analog-validf src/main.cpp)
target_compile_features(exp196-reject-analog-validf PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp196-reject-analog-validf PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp196-reject-analog-validf PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
