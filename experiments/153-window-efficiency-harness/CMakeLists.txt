add_executable(exp153-window-efficiency-harness src/main.cpp)
target_compile_features(exp153-window-efficiency-harness PRIVATE cxx_std_17)

if(MSVC)
    target_compile_options(exp153-window-efficiency-harness PRIVATE /O2 /W4 /permissive-)
else()
    target_compile_options(exp153-window-efficiency-harness PRIVATE -O2 -Wall -Wextra -Wpedantic)
endif()
