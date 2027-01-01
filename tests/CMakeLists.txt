# Correlation - Liquid and Amorphous Solid Analysis Tool
# Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
# SPDX-License-Identifier: AGPL-3.0-only
# Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#-----------------------------------------------------------
# Testing setup (using GoogleTest)
#-----------------------------------------------------------

include(GoogleTest)

#-----------------------------------------------------------
# 1. Unit Tests (Unitary logic and limit cases)
#-----------------------------------------------------------
add_executable(correlation_unit_tests
    unit/core/AtomTests.cpp
    unit/core/CellTests.cpp
    unit/core/PropertyTableTests.cpp
    unit/core/CoreEdgeCaseTests.cpp
    unit/core/TrajectoryTests.cpp
    unit/core/BondCutoffEngineTests.cpp
    unit/core/VelocityIntegratorTests.cpp
    unit/core/TrajectoryFilterTests.cpp
    unit/core/NeighborGraphTests.cpp
    unit/core/MappedFileTests.cpp
    unit/core/GPUPortabilityTests.cpp
    unit/core/SymmetryServiceTests.cpp
    unit/core/KPathGeneratorTests.cpp
    unit/core/VolumetricGridTests.cpp
    unit/results/CalculationResultTests.cpp
    unit/results/CastepParsersTests.cpp
    unit/results/CastepGeomMagresTests.cpp
    unit/results/LammpsParsersTests.cpp
    unit/results/VaspParsersAndDecksTests.cpp
    unit/results/QeParserTests.cpp
    unit/results/QePhononXsfTests.cpp
    unit/results/DmolParserTests.cpp
    unit/results/VaspTextParsersTests.cpp
    unit/results/Phase2VaspCastepTests.cpp
    unit/analysis/EquationOfStateFitterTests.cpp
    unit/calculators/WorkFunctionCalculatorTests.cpp
    unit/calculators/FatBandAnalyzerTests.cpp
    unit/calculators/ElectronicAnalyzersTests.cpp
    unit/calculators/PhononAnalyzersTests.cpp
    unit/calculators/VolumetricToolsTests.cpp
    unit/calculators/VolumetricAlgebraTests.cpp
    unit/analysis/ThermoExtensionsTests.cpp
    unit/analysis/ThermochemistryNebTests.cpp
    unit/app/HubCalculationServiceTests.cpp
    unit/builders/StructureBuildersTests.cpp
    unit/builders/AdvancedBuildersTests.cpp
    unit/builders/StructureEditStackTests.cpp
    unit/decks/DftTaskSpecTests.cpp
    unit/decks/PpMetadataRegistryTests.cpp
    unit/decks/QeDeckGeneratorTests.cpp
    unit/decks/DmolDeckGeneratorTests.cpp
    unit/decks/DftDeckDispatcherTests.cpp
    unit/decks/InputDeckGeneratorsTests.cpp
    unit/workspace/WorkspaceManagerTests.cpp
    unit/workflows/WorkflowDagTests.cpp
    unit/readers/FileReaderTests.cpp
    unit/readers/MalformedInputTests.cpp
    unit/writers/WriterTests.cpp
    unit/writers/CubeWriterTests.cpp
    unit/writers/RoundTripTests.cpp
    unit/writers/StructureWriterTests.cpp
    unit/readers/VaspReaderTests.cpp
    unit/readers/XdatcarReaderTests.cpp
    unit/readers/VaspOutcarReaderTests.cpp
    unit/readers/XYZReaderTests.cpp
    unit/readers/MaceReaderTests.cpp
    unit/readers/ChgnetReaderTests.cpp
    unit/readers/GapReaderTests.cpp
    unit/readers/NequipReaderTests.cpp
    unit/readers/QEReaderTests.cpp
    unit/readers/CP2KReaderTests.cpp
    unit/readers/OrcaReaderTests.cpp
    unit/readers/GpawReaderTests.cpp
    unit/readers/AbinitReaderTests.cpp
    unit/readers/DftbReaderTests.cpp
    unit/readers/GromacsReaderTests.cpp
    unit/readers/PdbReaderTests.cpp
    unit/readers/ArcReaderTests.cpp
    unit/readers/CarReaderTests.cpp
    unit/readers/CellReaderTests.cpp
    unit/readers/CifReaderTests.cpp
    unit/readers/CastepMdReaderTests.cpp
    unit/readers/LammpsDumpReaderTests.cpp
    unit/readers/NaturalSortTests.cpp
    unit/readers/OnetepDatReaderTests.cpp
    unit/readers/OutmolReaderTests.cpp
    unit/calculators/DihedralCalculatorTests.cpp
    unit/calculators/MotifFinderTests.cpp
    unit/calculators/RDFCalculatorTests.cpp
    unit/calculators/XRDCalculatorTests.cpp
    unit/calculators/PADCalculatorTests.cpp
    unit/calculators/VACFCalculatorTests.cpp
    unit/calculators/VDOSCalculatorTests.cpp
    unit/calculators/DADCalculatorTests.cpp
    unit/calculators/RDCalculatorTests.cpp
    unit/calculators/RingCellTests.cpp
    unit/calculators/BaselineRegressionTests.cpp
    unit/calculators/StructureFactorCalculatorTests.cpp
    unit/calculators/SteinhardtCalculatorTests.cpp
    unit/calculators/CNACalculatorTests.cpp
    unit/calculators/HBondCalculatorTests.cpp
    unit/calculators/SDFCalculatorTests.cpp
    unit/calculators/SurfaceMeshCalculatorTests.cpp
    unit/calculators/PorousAnalyzerTests.cpp
    unit/calculators/ClusterCalculatorTests.cpp
    unit/calculators/LocalEntropyCalculatorTests.cpp
    unit/calculators/TenWoldeFrenkelCalculatorTests.cpp
    unit/calculators/TetrahedralCalculatorTests.cpp
    unit/calculators/G6CalculatorTests.cpp
    unit/calculators/VoronoiCalculatorTests.cpp
    unit/calculators/ChiralityCalculatorTests.cpp
    unit/calculators/CrystalDefectCalculatorsTests.cpp
    unit/calculators/DXACalculatorTests.cpp
    unit/calculators/PTMGrainTests.cpp
    unit/calculators/WignerSeitzCalculatorTests.cpp
    unit/calculators/HyperuniformityCalculatorTests.cpp
    unit/calculators/MLIPCalculatorTests.cpp
    unit/calculators/EliashbergCalculatorTests.cpp
    unit/calculators/FrozenPhononCalculatorTests.cpp
    unit/calculators/InfraredRamanCalculatorTests.cpp
    unit/calculators/OpticalAndPhonopyTests.cpp
    unit/calculators/Phase4SpecialistEnginesTests.cpp
    unit/simulation/SimulationDriversTests.cpp
    unit/simulation/ClosedLoopTests.cpp
    unit/calculators/SpinChargeCorrelationTests.cpp
    unit/calculators/LDOSPostProcessorTests.cpp
    unit/calculators/TDOSCalculatorTests.cpp
    unit/mlip/PeriodicGraphBuilderTests.cpp
    unit/mlip/TorchGNNModelTests.cpp
    unit/mlip/MaceGNNModelTests.cpp
    unit/mlip/OrbV3GNNModelTests.cpp
    unit/mlip/MLIPModelFactoryTests.cpp
    unit/mlip/GraphDescriptorsTests.cpp
    unit/calculators/GPUSteinhardtCalculatorTests.cpp
    unit/calculators/GPUDistanceCalculatorTests.cpp
    unit/calculators/GPUSQCalculatorTests.cpp
    unit/calculators/GPUXRDCalculatorTests.cpp
    unit/calculators/SYCLCalculatorTests.cpp
    unit/physics/PhysicalDataTests.cpp
    unit/calculators/AngleCalculatorTests.cpp
    unit/calculators/CNCalculatorTests.cpp
    unit/calculators/DistanceCalculatorTests.cpp
    unit/calculators/MSDCalculatorTests.cpp
    unit/calculators/CalculatorFactoryTests.cpp
    unit/readers/ReaderFactoryTests.cpp
    unit/writers/WriterFactoryTests.cpp
    unit/writers/ArrowWriterTests.cpp
    unit/writers/M4IoExportersTests.cpp
    unit/plotters/ColormapServiceTests.cpp
    unit/plotters/SvgPlotterTests.cpp
    unit/plotters/PdfPlotterTests.cpp
    unit/plotters/PathFontTests.cpp
    unit/utils/SIMDUtilsTests.cpp
    unit/utils/ZipArchiveWriterTests.cpp
    unit/math/Vector3Tests.cpp
    unit/math/Matrix3Tests.cpp
    unit/math/PrecisionTests.cpp
    unit/math/SpecialFunctionsTests.cpp
    unit/math/SmoothingTests.cpp
    unit/math/FFTUtilsTests.cpp
    unit/math/EigensolverTests.cpp
    unit/math/ConstantsTests.cpp
    unit/render3d/Math3DTests.cpp
    unit/render3d/Camera3DTests.cpp
    unit/render3d/RayPickerTests.cpp
    unit/render3d/Scene3DTests.cpp
    unit/render3d/SoftwareRasterizerTests.cpp
    unit/render3d/RenderEngineFactoryTests.cpp
    unit/render3d/LodControllerTests.cpp
    unit/render3d/TrajectoryStreamerTests.cpp
    unit/render3d/MiniPlotRendererTests.cpp
    unit/render3d/PublicationRayTracerTests.cpp
    unit/render3d/MultiViewportTimelineTests.cpp
    unit/render3d/VolumetricSceneAdapterTests.cpp
    unit/analysis/CorrelationEngineTests.cpp
    unit/analysis/CutoffSanityCheckerTests.cpp
    unit/analysis/DistributionPostProcessorTests.cpp
    unit/analysis/FirstMinimumDetectorTests.cpp
    unit/analysis/PeakIntegrationTests.cpp
    unit/analysis/PerFrameDistributionStoreTests.cpp
    unit/analysis/StructuralElectronicCorrelationTests.cpp
    unit/pipeline/ExpressionAndModifiersTests.cpp
    unit/pipeline/PipelineEngineTests.cpp
    unit/pipeline/PipelineSerializerTests.cpp
    unit/pipeline/AnalysisModifiersTests.cpp
    unit/pipeline/Phase3ModifiersTests.cpp
    unit/app/AnalysisDispatcherTests.cpp
    unit/app/BondCutoffMapperTests.cpp
    unit/app/HubPlotAdapterTests.cpp
    unit/app/BondCutoffServiceTests.cpp
    unit/app/DomainPresetRegistryTests.cpp
    unit/app/PhysicsServiceTests.cpp
    unit/app/PlotExportServiceTests.cpp
    unit/app/PresetManagerTests.cpp
    unit/app/SettingsManagerTests.cpp
    unit/app/TrajectoryLoaderTests.cpp
    unit/app/UpdateCheckerTests.cpp
    unit/app/ValidationRuleServiceTests.cpp
    unit/cli/CliParserTests.cpp
    unit/inverse/InverseP1Tests.cpp
    unit/inverse/InverseP2Tests.cpp
    unit/inverse/InverseP3Tests.cpp
    unit/inverse/InverseP5Tests.cpp
)

target_link_libraries(correlation_unit_tests PRIVATE
    "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
    correlation_inverse
    cli_parser_obj
    app_services_obj
    miniz
    TBB::tbb
    GTest::gtest
    GTest::gmock
    GTest::gtest_main
)
if(WIN32)
    target_link_libraries(correlation_unit_tests PRIVATE wininet Shell32)
endif()
add_dependencies(correlation_unit_tests correlation_lib cli_parser_obj app_services_obj)
if(CORRELATION_HAS_VULKAN)
    target_sources(correlation_unit_tests PRIVATE
        unit/render3d/VulkanOffscreenTargetTests.cpp
        unit/render3d/VulkanPipelineManagerTests.cpp
        unit/render3d/VulkanBufferManagerTests.cpp
        unit/render3d/VulkanRenderEngineTests.cpp
        unit/render3d/VulkanComputeServiceTests.cpp
    )
endif()
# (Definitions and discovery are configured at the end of the file in a loop)

#-----------------------------------------------------------
# 2. Functional Tests (Real-world scenarios)
#-----------------------------------------------------------
add_executable(correlation_functional_tests
    functional/core/CellTests.cpp
    functional/core/AtomTests.cpp
    functional/core/NeighborGraphTests.cpp
    functional/core/TrajectoryTests.cpp
    functional/core/MappedFileTests.cpp
    functional/analysis/StructureAnalyzerTests.cpp
    functional/analysis/TrajectoryAnalyzerTests.cpp
    functional/analysis/DynamicsAnalyzerTests.cpp
    functional/analysis/NumericalParityTests.cpp
    functional/analysis/ThreadDeterminismTests.cpp
    functional/analysis/InvarianceTests.cpp
    functional/analysis/EdgeCaseMatrixTests.cpp
    functional/analysis/GoldenRegressionTests.cpp
    functional/app/ServiceIntegrationTests.cpp
)

target_link_libraries(correlation_functional_tests PRIVATE
    "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
    app_services_obj
    TBB::tbb
    GTest::gtest
    GTest::gmock
    GTest::gtest_main
)
add_dependencies(correlation_functional_tests correlation_lib app_services_obj)


#-----------------------------------------------------------
# 2.5 Workflow Integrity Tests (Cross-stage contracts & real corpus)
#-----------------------------------------------------------
add_executable(correlation_workflow_tests
    workflow/ParserToAnalyzerWorkflowTests.cpp
    workflow/PipelineIntegrityTests.cpp
    workflow/RoundTripIoWorkflowTests.cpp
)

target_link_libraries(correlation_workflow_tests PRIVATE
    "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
    cli_parser_obj
    app_services_obj
    TBB::tbb
    GTest::gtest
    GTest::gmock
    GTest::gtest_main
)
add_dependencies(correlation_workflow_tests correlation_lib cli_parser_obj app_services_obj)


#-----------------------------------------------------------
# 3. GUI tests (requires Slint — runs on platforms with a display)
#-----------------------------------------------------------
if(BUILD_GUI)
    add_executable(correlation_gui_tests
        functional/app/AppControllerTests.cpp
        functional/app/SlintSvgIntegrationTests.cpp
        unit/app/BondCutoffControllerTests.cpp
        unit/app/OptionsResetServiceTests.cpp
        unit/app/OptionsSyncServiceTests.cpp
        unit/app/PipelineControllerTests.cpp
        unit/app/PlotExportManagerTests.cpp
        unit/app/PlotMarkerManagerTests.cpp
        unit/app/PlotRenderPipelineTests.cpp
        unit/app/PlotSeriesManagerTests.cpp
        unit/app/PlotTableFormatterTests.cpp
        unit/app/PlotViewportNavigatorTests.cpp
        unit/app/SteinhardtLRUCacheTests.cpp
        unit/app/Structure3DControllerPhaseSearchTests.cpp
        unit/app/Structure3DControllerTests.cpp
        unit/app/Structure3DControllerDistributionTests.cpp
    )

    target_link_libraries(correlation_gui_tests PRIVATE
        "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
        app_services_obj
        app_gui_obj
        TBB::tbb
        GTest::gtest
        GTest::gmock
        GTest::gtest_main
        Slint::Slint
        nfd
    )
    add_dependencies(correlation_gui_tests correlation_lib app_services_obj app_gui_obj)

    # Link platform-specific deps required by a statically-built Slint
    link_slint_platform_deps(correlation_gui_tests)
endif()

# Configure common test target settings and discovery
set(TEST_TARGETS correlation_unit_tests correlation_functional_tests correlation_workflow_tests)
if(BUILD_GUI)
    list(APPEND TEST_TARGETS correlation_gui_tests)
endif()

foreach(tgt IN LISTS TEST_TARGETS)
    target_include_directories(${tgt} PRIVATE ${CMAKE_SOURCE_DIR}/include ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(${tgt} PRIVATE _USE_MATH_DEFINES)
    if(MSVC)
        target_compile_options(${tgt} PRIVATE /FI "${CMAKE_CURRENT_SOURCE_DIR}/PrecisionTestHelper.hpp" /external:W0 /we4244 /we4267 /we4305)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        target_compile_options(${tgt} PRIVATE -include "${CMAKE_CURRENT_SOURCE_DIR}/PrecisionTestHelper.hpp" -Wfloat-conversion -Wimplicit-float-conversion -Wshorten-64-to-32 -Werror=float-conversion -Werror=implicit-float-conversion -Werror=shorten-64-to-32)
    elseif(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(${tgt} PRIVATE -include "${CMAKE_CURRENT_SOURCE_DIR}/PrecisionTestHelper.hpp" -Wfloat-conversion -Werror=float-conversion)
    else()
        target_compile_options(${tgt} PRIVATE -include "${CMAKE_CURRENT_SOURCE_DIR}/PrecisionTestHelper.hpp")
    endif()
    bundle_windows_dlls(${tgt})
    if(BUILD_WITH_CUDA)
        set_target_properties(${tgt} PROPERTIES CUDA_STANDARD 20)
    endif()
    if(BUILD_WITH_HIP)
        set_target_properties(${tgt} PROPERTIES HIP_STANDARD 20)
    endif()
    set(_gtest_timeout 180)
    if(ENABLE_COVERAGE OR CORRELATION_SANITIZE)
        set(_gtest_timeout 600)
    endif()
    set(_gtest_label "unit")
    if(tgt STREQUAL "correlation_functional_tests")
        set(_gtest_label "functional")
    elseif(tgt STREQUAL "correlation_workflow_tests")
        set(_gtest_label "workflow")
    elseif(tgt STREQUAL "correlation_gui_tests")
        set(_gtest_label "gui")
    endif()
    gtest_discover_tests(${tgt}
        DISCOVERY_MODE PRE_TEST
        DISCOVERY_TIMEOUT 120
        PROPERTIES TIMEOUT ${_gtest_timeout} LABELS "${_gtest_label}"
    )
endforeach()

#-----------------------------------------------------------
# Python binding smoke test (only when bindings are built)
#-----------------------------------------------------------
if(BUILD_PYTHON_BINDINGS)
    find_package(Python3 COMPONENTS Interpreter REQUIRED)

    # The shared module is placed in the bindings build directory.
    set(CORRELATION_PY_DIR "${CMAKE_BINARY_DIR}/src/bindings")

    add_test(
        NAME PythonBindings
        COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/test_bindings.py"
    )

    add_test(
        NAME PythonDisorderDescriptors
        COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_disorder_descriptors.py"
    )

    # Make the .so importable without installing (cross-platform path list separator).
    set_tests_properties(PythonBindings PythonDisorderDescriptors PROPERTIES
        ENVIRONMENT_MODIFICATION "PYTHONPATH=path_list_prepend:${PROJECT_SOURCE_DIR}/python;PYTHONPATH=path_list_prepend:${CORRELATION_PY_DIR}"
        DEPENDS      _correlation
        LABELS       "python;bindings"
    )

    execute_process(
        COMMAND "${Python3_EXECUTABLE}" -c "import pytest"
        RESULT_VARIABLE _CORRELATION_PYTEST_RC
        OUTPUT_QUIET ERROR_QUIET
    )
    if(_CORRELATION_PYTEST_RC EQUAL 0)
        add_test(
            NAME PythonWorkflowParity
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_workflow_parity.py"
        )
        add_test(
            NAME PythonHypothesisProperties
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_properties_hypothesis.py"
        )
        add_test(
            NAME PythonVaspCastepParsers
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_vasp_castep_parsers.py"
        )
        add_test(
            NAME PythonOvitoModifiers
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_ovito_modifiers.py"
        )
        add_test(
            NAME PythonSimulationDrivers
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_simulation_drivers.py"
        )
        add_test(
            NAME PythonClosedLoop
            COMMAND "${Python3_EXECUTABLE}" -m pytest "${CMAKE_CURRENT_SOURCE_DIR}/test_closed_loop.py"
        )
        set_tests_properties(
            PythonWorkflowParity PythonHypothesisProperties
            PythonVaspCastepParsers PythonOvitoModifiers
            PythonSimulationDrivers PythonClosedLoop
            PROPERTIES
                ENVIRONMENT_MODIFICATION "PYTHONPATH=path_list_prepend:${PROJECT_SOURCE_DIR}/python;PYTHONPATH=path_list_prepend:${CORRELATION_PY_DIR}"
                DEPENDS      _correlation
                LABELS       "python;workflow"
        )
        set_tests_properties(PythonHypothesisProperties PROPERTIES SKIP_RETURN_CODE 5)
    endif()
endif()

#-----------------------------------------------------------
# Microbenchmarks (Google Benchmark)
#-----------------------------------------------------------
if(BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

#-----------------------------------------------------------
# Parallel test runner target (ninja check / cmake --build build --target check)
#-----------------------------------------------------------
include(ProcessorCount)
ProcessorCount(NPROC)
if(NPROC EQUAL 0)
    set(NPROC 1)
endif()

add_custom_target(check
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR} -j ${NPROC} --output-on-failure
    USES_TERMINAL
    COMMENT "Running CTest across ${NPROC} parallel workers..."
)

add_custom_target(check-unit
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR} -L unit -j ${NPROC} --output-on-failure
    USES_TERMINAL
    COMMENT "Running fast unit test tier across ${NPROC} parallel workers..."
)

add_custom_target(check-workflow
    COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR} -L workflow -j ${NPROC} --output-on-failure
    USES_TERMINAL
    COMMENT "Running workflow integrity tier across ${NPROC} parallel workers..."
)
