add_executable(igv_cpp_tests test_readers.cpp)
target_link_libraries(igv_cpp_tests PRIVATE igv::igv)
target_compile_features(igv_cpp_tests PRIVATE cxx_std_20)
target_compile_definitions(igv_cpp_tests PRIVATE IGVCPP_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data")

find_program(SAMTOOLS_EXECUTABLE samtools)
find_program(BGZIP_EXECUTABLE bgzip)
find_program(TABIX_EXECUTABLE tabix)
if(SAMTOOLS_EXECUTABLE AND BGZIP_EXECUTABLE AND TABIX_EXECUTABLE)
    set(GENERATED_DIR "${CMAKE_CURRENT_BINARY_DIR}/generated")
    add_custom_command(
        OUTPUT "${GENERATED_DIR}/reads.bam" "${GENERATED_DIR}/reads.bam.bai"
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${GENERATED_DIR}"
        COMMAND "${SAMTOOLS_EXECUTABLE}" view -b -o "${GENERATED_DIR}/reads.bam" "${CMAKE_CURRENT_SOURCE_DIR}/data/reads.sam"
        COMMAND "${SAMTOOLS_EXECUTABLE}" index -o "${GENERATED_DIR}/reads.bam.bai" "${GENERATED_DIR}/reads.bam"
        DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/data/reads.sam"
        VERBATIM
    )
    add_custom_command(
        OUTPUT "${GENERATED_DIR}/variants.vcf.gz" "${GENERATED_DIR}/variants.vcf.gz.tbi"
        COMMAND "${CMAKE_COMMAND}" -E make_directory "${GENERATED_DIR}"
        COMMAND "${BGZIP_EXECUTABLE}" -f -o "${GENERATED_DIR}/variants.vcf.gz" "${CMAKE_CURRENT_SOURCE_DIR}/data/variants.vcf"
        COMMAND "${TABIX_EXECUTABLE}" -f -p vcf "${GENERATED_DIR}/variants.vcf.gz"
        DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/data/variants.vcf"
        VERBATIM
    )
    add_custom_target(igv_cpp_test_indexes
        DEPENDS "${GENERATED_DIR}/reads.bam" "${GENERATED_DIR}/reads.bam.bai"
                "${GENERATED_DIR}/variants.vcf.gz" "${GENERATED_DIR}/variants.vcf.gz.tbi")
    add_dependencies(igv_cpp_tests igv_cpp_test_indexes)
    target_compile_definitions(igv_cpp_tests PRIVATE IGVCPP_GENERATED_DATA="${GENERATED_DIR}")
endif()

if(EXISTS "${PROJECT_SOURCE_DIR}/igv-main/test/data")
    target_compile_definitions(igv_cpp_tests PRIVATE IGVCPP_IGV_DATA="${PROJECT_SOURCE_DIR}/igv-main/test/data")
endif()
add_test(NAME igv_cpp_tests COMMAND igv_cpp_tests)

add_executable(igv_cpp_extended_tests test_extended.cpp)
# The extended tests build bgzipped, tabix-indexed, and BCF fixtures with htslib.
target_link_libraries(igv_cpp_extended_tests PRIVATE igv::igv PkgConfig::HTSLIB)
target_compile_features(igv_cpp_extended_tests PRIVATE cxx_std_20)
target_compile_definitions(igv_cpp_extended_tests PRIVATE IGVCPP_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data")
if(TARGET igv_cpp_test_indexes)
    add_dependencies(igv_cpp_extended_tests igv_cpp_test_indexes)
    target_compile_definitions(igv_cpp_extended_tests PRIVATE IGVCPP_GENERATED_DATA="${GENERATED_DIR}")
endif()
if(EXISTS "${PROJECT_SOURCE_DIR}/igv-main/test/data")
    target_compile_definitions(igv_cpp_extended_tests PRIVATE IGVCPP_IGV_DATA="${PROJECT_SOURCE_DIR}/igv-main/test/data")
endif()
add_test(NAME igv_cpp_extended_tests COMMAND igv_cpp_extended_tests)

add_executable(igv_cpp_oracle conformance/cpp_oracle.cpp)
target_link_libraries(igv_cpp_oracle PRIVATE igv::igv)
target_compile_features(igv_cpp_oracle PRIVATE cxx_std_20)

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/igv-main/test/data")
    add_executable(igv_cpp_remote_tests test_remote.cpp)
    target_link_libraries(igv_cpp_remote_tests PRIVATE igv::igv)
    target_compile_features(igv_cpp_remote_tests PRIVATE cxx_std_20)
    set(REMOTE_GENERATED_ARG "")
    if(TARGET igv_cpp_test_indexes)
        add_dependencies(igv_cpp_remote_tests igv_cpp_test_indexes)
        set(REMOTE_GENERATED_ARG "${GENERATED_DIR}")
    endif()
    add_test(
        NAME igv_cpp_remote_tests
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/http_range_test.py"
                "$<TARGET_FILE:igv_cpp_remote_tests>" "${PROJECT_SOURCE_DIR}" ${REMOTE_GENERATED_ARG}
    )
endif()
