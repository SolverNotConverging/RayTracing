foreach (name IN ITEMS geometry material sequence refinement field antenna cylinder_return beam spreading
                       images interfaces channel diffraction radar)
    add_executable(test_${name} test_${name}.cpp)
    target_link_libraries(test_${name} PRIVATE RayTracing::RayTracing)
    target_compile_definitions(test_${name} PRIVATE TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/../data")
    if (name STREQUAL "spreading")
        add_test(NAME ${name} COMMAND test_${name}
                "${CMAKE_CURRENT_BINARY_DIR}/spreading")
    else ()
        add_test(NAME ${name} COMMAND test_${name})
    endif ()
endforeach ()
