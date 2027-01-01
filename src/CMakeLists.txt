# Correlation - Liquid and Amorphous Solid Analysis Tool

set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Readers as an OBJECT library to ensure static registration triggers
add_library(readers_obj OBJECT
    readers/ArcReader.cpp
    readers/CarReader.cpp
    readers/CellReader.cpp
    readers/CastepMdReader.cpp
    readers/CastepGeomReader.cpp
    readers/CifReader.cpp
    readers/GromacsReader.cpp
    readers/LammpsDumpReader.cpp
    readers/OnetepDatReader.cpp
    readers/OutmolReader.cpp
    readers/PdbReader.cpp
    readers/VaspReader.cpp
    readers/VaspOutcarReader.cpp
    readers/XdatcarReader.cpp
    readers/FileReader.cpp
    readers/ReaderFactory.cpp
    readers/QEReader.cpp
    readers/CP2KReader.cpp
    readers/XYZReader.cpp
    readers/OrcaReader.cpp
    readers/GpawReader.cpp
    readers/AbinitReader.cpp
    readers/DftbReader.cpp
    readers/MaceReader.cpp
    readers/ChgnetReader.cpp
    readers/GapReader.cpp
    readers/NequipReader.cpp
    readers/LammpsDataReader.cpp
    readers/DcdReader.cpp
)
target_include_directories(readers_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)

target_link_libraries(readers_obj PRIVATE correlation_config correlation_simd_options)

# Calculators as an OBJECT library to ensure static registration triggers
add_library(calculators_obj OBJECT
    # Base and factory
    calculators/CalculatorFactory.cpp

    # Machine learning calculators
    calculators/ml/EliashbergCalculator.cpp
    calculators/ml/FrozenPhononCalculator.cpp
    calculators/ml/MLIPCalculator.cpp
    calculators/ml/SpinCorrelationCalculator.cpp
    calculators/ml/ChargeCorrelationCalculator.cpp

    # Spatial calculators
    calculators/spatial/AngleCalculator.cpp
    calculators/spatial/ClusterCalculator.cpp
    calculators/spatial/CNACalculator.cpp
    calculators/spatial/CNCalculator.cpp
    calculators/spatial/DADCalculator.cpp
    calculators/spatial/DihedralCalculator.cpp
    calculators/spatial/DistanceCalculator.cpp
    calculators/spatial/G6Calculator.cpp
    calculators/spatial/HBondCalculator.cpp
    calculators/spatial/MotifFinder.cpp
    calculators/spatial/PADCalculator.cpp
    calculators/spatial/PorousAnalyzer.cpp
    calculators/spatial/RDCalculator.cpp
    calculators/spatial/RDFCalculator.cpp
    calculators/spatial/SDFCalculator.cpp
    calculators/spatial/SurfaceMeshCalculator.cpp
    calculators/spatial/VoronoiCalculator.cpp

    # Order and symmetry calculators
    calculators/order/AcklandJonesCalculator.cpp
    calculators/order/AtomicStrainCalculator.cpp
    calculators/order/ChiralityCalculator.cpp
    calculators/order/CSPCalculator.cpp
    calculators/order/DiamondIDCalculator.cpp
    calculators/order/GrainSegmentationCalculator.cpp
    calculators/order/HyperuniformityCalculator.cpp
    calculators/order/LocalEntropyCalculator.cpp
    calculators/order/PTMCalculator.cpp
    calculators/order/SteinhardtCalculator.cpp
    calculators/order/SteinhardtHarmonics.cpp
    calculators/order/DXACalculator.cpp
    calculators/order/dxa/DxaReferenceLattices.cpp
    calculators/order/dxa/DxaSkeletonExtractor.cpp
    calculators/order/dxa/DxaBurgersIntegrator.cpp
    calculators/order/TenWoldeFrenkelCalculator.cpp
    calculators/order/TetrahedralCalculator.cpp
    calculators/order/WignerSeitzCalculator.cpp

    # Temporal / dynamic calculators
    calculators/temporal/MSDCalculator.cpp
    calculators/temporal/VACFCalculator.cpp
    calculators/temporal/VDOSCalculator.cpp

    # Scattering and reciprocal space calculators
    calculators/scattering/LDOSPostProcessor.cpp
    calculators/scattering/StructureFactorCalculator.cpp
    calculators/scattering/ReciprocalMeshBuilder.cpp
    calculators/scattering/NufftScatteringKernel.cpp
    calculators/scattering/TDOSCalculator.cpp
    calculators/scattering/XRDCalculator.cpp
)

if(NOT (BUILD_WITH_CUDA OR BUILD_WITH_HIP))
    set_source_files_properties(
        calculators/gpu/GPUSQCalculator.cu
        calculators/gpu/GPUDistanceCalculator.cu
        calculators/gpu/GPUSteinhardtCalculator.cu
        calculators/gpu/GPUXRDCalculator.cu
        PROPERTIES LANGUAGE CXX
    )
    target_sources(calculators_obj PRIVATE
        calculators/gpu/GPUSQCalculator.cu
        calculators/gpu/GPUDistanceCalculator.cu
        calculators/gpu/GPUSteinhardtCalculator.cu
        calculators/gpu/GPUXRDCalculator.cu
    )
endif()
target_sources(calculators_obj PRIVATE
    calculators/gpu/GPUBackend.cpp
    calculators/gpu/SYCLUtils.cpp
)
target_include_directories(calculators_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(calculators_obj PRIVATE TBB::tbb voro++)
target_compile_definitions(calculators_obj PRIVATE _PSTL_PAR_BACKEND_TBB)
target_link_libraries(calculators_obj PRIVATE correlation_config correlation_simd_options)

# Optional GPU-accelerated calculators (CUDA / HIP)
if(BUILD_WITH_CUDA OR BUILD_WITH_HIP)
    add_library(gpu_calculators_obj OBJECT
        calculators/gpu/GPUSQCalculator.cu
        calculators/gpu/GPUDistanceCalculator.cu
        calculators/gpu/GPUSteinhardtCalculator.cu
        calculators/gpu/GPUXRDCalculator.cu
    )
    target_include_directories(gpu_calculators_obj PRIVATE
        ${PROJECT_SOURCE_DIR}/include
    )
    target_link_libraries(gpu_calculators_obj PRIVATE
        TBB::tbb
        correlation_config
        correlation_simd_options
    )
    if(BUILD_WITH_CUDA)
        target_link_libraries(gpu_calculators_obj PRIVATE CUDA::cudart)
        target_compile_options(gpu_calculators_obj PRIVATE $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CUDA_COMPILER_ID:NVIDIA>>:--expt-relaxed-constexpr>)
        set_target_properties(gpu_calculators_obj PROPERTIES
            CUDA_STANDARD 23
            POSITION_INDEPENDENT_CODE ON
        )
    elseif(BUILD_WITH_HIP)
        set_target_properties(gpu_calculators_obj PROPERTIES
            HIP_STANDARD 20
            POSITION_INDEPENDENT_CODE ON
        )
    endif()
endif()

# Writers as an OBJECT library to ensure static registration triggers
set(WRITERS_SOURCES
    writers/CSVWriter.cpp
    writers/ExportBundleWriter.cpp
    writers/FileWriter.cpp
    writers/MeshExporter.cpp
    writers/CubeWriter.cpp
    writers/PhonopyExporter.cpp
    writers/WriterFactory.cpp
    writers/structure/StructureWriterFactory.cpp
    writers/structure/PoscarWriter.cpp
    writers/structure/QeInputWriter.cpp
    writers/structure/CellWriter.cpp
    writers/structure/CifWriter.cpp
    writers/structure/CarWriter.cpp
    writers/structure/LammpsDataWriter.cpp
    writers/structure/LammpsDumpWriter.cpp
    writers/structure/ExtXyzWriter.cpp
    writers/structure/StructureConverter.cpp
)
if(BUILD_WITH_ARROW)
    list(APPEND WRITERS_SOURCES writers/ArrowWriter.cpp)
endif()
if(BUILD_WITH_HDF5)
    list(APPEND WRITERS_SOURCES writers/HDF5Writer.cpp)
endif()

add_library(writers_obj OBJECT ${WRITERS_SOURCES})
target_include_directories(writers_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(writers_obj PRIVATE correlation_config correlation_simd_options miniz)
if(BUILD_WITH_HDF5)
    target_link_libraries(writers_obj PRIVATE HighFive HDF5::HDF5 HDF5::HDF5_HL)
endif()
if(BUILD_WITH_ARROW)
    target_link_libraries(writers_obj PRIVATE arrow_shared parquet_shared)
endif()

# MLIP as an OBJECT library
set(MLIP_SOURCES
    mlip/PeriodicGraphBuilder.cpp
    mlip/PeriodicGraphBasis.cpp
    mlip/OrbGraphBuilder.cpp
    mlip/TorchGNNModel.cpp
    mlip/MaceGNNModel.cpp
    mlip/OrbV3GNNModel.cpp
    mlip/MLIPModelFactory.cpp
    mlip/GraphDescriptors.cpp
)

add_library(mlip_obj OBJECT ${MLIP_SOURCES})
target_include_directories(mlip_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(mlip_obj PRIVATE TBB::tbb correlation_config correlation_simd_options)
if(CORRELATION_ENABLE_LIBTORCH AND Torch_FOUND)
    target_link_libraries(mlip_obj PRIVATE "${TORCH_LIBRARIES}")
    target_include_directories(mlip_obj PRIVATE ${TORCH_INCLUDE_DIRS})
endif()

# Plotters as an OBJECT library
set(PLOTTERS_SOURCES
    plotters/ColormapService.cpp
    plotters/luts/ColormapLutCoolwarm.cpp
    plotters/luts/ColormapLutPlasma.cpp
    plotters/luts/ColormapLutTurbo.cpp
    plotters/luts/ColormapLutViridis.cpp
    plotters/PathFont.cpp
    plotters/PdfPlotter.cpp
    plotters/pdf/PdfComparisonRenderer.cpp
    plotters/pdf/PdfHistogramRenderer.cpp
    plotters/PngPlotter.cpp
    plotters/SvgHistogramRenderer.cpp
    plotters/svg/SvgEmitter.cpp
    plotters/svg/SvgEmitterAxes.cpp
    plotters/svg/SvgSeriesAnalytics.cpp
    plotters/SvgComparisonRenderer.cpp
    plotters/fonts/RobotoData_ASCII_1.cpp
    plotters/fonts/RobotoData_ASCII_2.cpp
    plotters/fonts/RobotoData_Extended.cpp
)

add_library(plotters_obj OBJECT ${PLOTTERS_SOURCES})
target_include_directories(plotters_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(plotters_obj PRIVATE correlation_config correlation_simd_options correlation_pdfgen)

# 3D Render Engine as an OBJECT library
set(RENDER3D_SOURCES
    render3d/Camera3D.cpp
    render3d/RayPicker.cpp
    render3d/Scene3D.cpp
    render3d/Scene3DCartesianBonds.cpp
    render3d/Scene3DPeriodicBonds.cpp
    render3d/Scene3DPropertyVisuals.cpp
    render3d/PolyhedraBuilder.cpp
    render3d/cpu/SoftwareRasterizer.cpp
    render3d/cpu/CpuRenderEngine.cpp
    render3d/RenderEngineFactory.cpp
    render3d/LodController.cpp
    render3d/TrajectoryStreamer.cpp
    render3d/MiniPlotRenderer.cpp
    render3d/PublicationRayTracer.cpp
    render3d/CameraTimeline.cpp
    render3d/MultiViewportRenderer.cpp
    render3d/VideoExporter.cpp
    render3d/VolumetricSceneAdapter.cpp
    render3d/PhononSceneAdapter.cpp
)

if(CORRELATION_HAS_VULKAN)
    list(APPEND RENDER3D_SOURCES
        render3d/vulkan/VulkanContext.cpp
        render3d/vulkan/VulkanDevice.cpp
        render3d/vulkan/VulkanBuffer.cpp
        render3d/vulkan/VulkanOffscreenTarget.cpp
        render3d/vulkan/VulkanPipelineManager.cpp
        render3d/vulkan/VulkanGeometryPipelines.cpp
        render3d/vulkan/VulkanMeshPipelines.cpp
        render3d/vulkan/VulkanComputePipelineManager.cpp
        render3d/vulkan/compute/VulkanComputeService.cpp
        render3d/vulkan/compute/VulkanComputeDispatch.cpp
        render3d/vulkan/VulkanBufferManager.cpp
        render3d/vulkan/VulkanRenderEngine.cpp
    )
endif()

add_library(render3d_obj OBJECT ${RENDER3D_SOURCES})
target_include_directories(render3d_obj PRIVATE
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(render3d_obj PRIVATE TBB::tbb correlation_config correlation_simd_options)
if(TARGET Vulkan::Vulkan)
    target_link_libraries(render3d_obj PRIVATE Vulkan::Vulkan)
endif()

# Add sources to library
add_library(correlation_lib STATIC
    core/Cell.cpp
    core/PropertyTable.cpp
    core/VolumetricGrid.cpp
    core/symmetry/SymmetryService.cpp
    core/kspace/KPathGenerator.cpp
    results/CalculationResult.cpp
    results/parsers/ResultParserFactory.cpp
    results/parsers/QeOutputParser.cpp
    results/parsers/QeElectronicParser.cpp
    results/parsers/QePhononParser.cpp
    results/parsers/XsfVolumetricReader.cpp
    results/parsers/DmolOutputParser.cpp
    results/parsers/DmolElectronicParser.cpp
    results/parsers/DmolGrdReader.cpp
    results/parsers/CastepOutputParser.cpp
    results/parsers/CastepBandsParser.cpp
    results/parsers/CastepBinaryParsers.cpp
    results/parsers/CastepPdosParser.cpp
    results/parsers/CastepPhononParser.cpp
    results/parsers/CastepDensityReader.cpp
    results/parsers/CastepGeomParser.cpp
    results/parsers/CastepMagresParser.cpp
    results/parsers/CubeVolumetricReader.cpp
    results/parsers/LammpsLogParser.cpp
    results/parsers/LammpsFixAveParser.cpp
    results/parsers/VasprunParser.cpp
    results/parsers/VaspVolumetricReader.cpp
    results/parsers/VaspOutcarParser.cpp
    results/parsers/VaspOszicarParser.cpp
    results/parsers/VaspDoscarParser.cpp
    results/parsers/VaspEigenvalParser.cpp
    results/parsers/VaspProcarParser.cpp
    calculators/electronic/BandGapCalculator.cpp
    calculators/electronic/DosAnalyzer.cpp
    calculators/electronic/FatBandAnalyzer.cpp
    calculators/electronic/BandStructureAnalyzer.cpp
    calculators/electronic/OpticalPropertiesCalculator.cpp
    calculators/electronic/OptaDosCalculator.cpp
    calculators/electronic/NmrSpectrumAnalyzer.cpp
    calculators/phonon/NeutronScatteringCalculator.cpp
    analysis/thermo/MechanicalAndCatalysisAnalyzer.cpp
    calculators/phonon/PhononThermodynamics.cpp
    calculators/phonon/InfraredRamanCalculator.cpp
    simulation/GeometryOptimizer.cpp
    simulation/MDDriver.cpp
    simulation/NEBDriver.cpp
    simulation/ActiveLearningSelector.cpp
    calculators/phonon/PhononSpectrumAnalyzer.cpp
    calculators/phonon/PhononModeAnimator.cpp
    calculators/volumetric/PlanarAverageCalculator.cpp
    calculators/volumetric/WorkFunctionCalculator.cpp
    calculators/volumetric/BaderAnalyzer.cpp
    calculators/volumetric/IsosurfaceExtractor.cpp
    calculators/volumetric/VolumetricAlgebra.cpp
    builders/StructureBuilders.cpp
    builders/AdvancedBuilders.cpp
    builders/StructureEditStack.cpp
    decks/DftTaskSpec.cpp
    decks/DftPreflightValidator.cpp
    decks/PpMetadataRegistry.cpp
    decks/QeDeckGenerator.cpp
    decks/DmolDeckGenerator.cpp
    decks/DftDeckDispatcher.cpp
    decks/InputDeckGenerators.cpp
    decks/PotcarAssembler.cpp
    decks/ConvergenceWorkflow.cpp
    decks/HpcJobBatcher.cpp
    workspace/WorkspaceManager.cpp
    workflows/WorkflowDag.cpp
    workflows/WorkflowGenerator.cpp
    app/services/HubCalculationService.cpp
    analysis/DistributionFunctions.cpp
    analysis/PerFrameDistributionStore.cpp
    analysis/DistributionPostProcessor.cpp
    analysis/DynamicsAnalyzer.cpp
    analysis/FirstMinimumDetector.cpp
    analysis/PeakIntegrationService.cpp
    analysis/CutoffSanityChecker.cpp
    analysis/CorrelationEngine.cpp
    analysis/StructuralElectronicCorrelation.cpp
    analysis/thermo/ThermoAnalyzer.cpp
    analysis/thermo/ThermochemistryCalculator.cpp
    analysis/thermo/NebProfileAnalyzer.cpp
    analysis/thermo/EquationOfStateFitter.cpp
    analysis/thermo/EosWorkflow.cpp
    analysis/thermo/ConvexHullAnalyzer.cpp
    analysis/thermo/TransportCalculator.cpp
    analysis/thermo/SpatialBinner.cpp
    analysis/thermo/ElasticConstantsCalculator.cpp
    core/NeighborGraph.cpp
    core/BondCutoffEngine.cpp
    core/VelocityIntegrator.cpp
    core/TrajectoryFilter.cpp
    analysis/StructureAnalyzer.cpp
    core/Trajectory.cpp
    analysis/TrajectoryAnalyzer.cpp
    pipeline/CalculatorModifierAdapter.cpp
    pipeline/CoreModifiers.cpp
    pipeline/AnalysisModifiers.cpp
    pipeline/Phase3Modifiers.cpp
    pipeline/ExpressionVM.cpp
    pipeline/ExpressionLexer.cpp
    pipeline/ExpressionCompiler.cpp
    pipeline/PipelineEngine.cpp
    pipeline/PipelineSerializer.cpp
    utils/ZipArchiveWriter.cpp
    $<TARGET_OBJECTS:readers_obj>
    $<TARGET_OBJECTS:calculators_obj>
    $<TARGET_OBJECTS:writers_obj>
    $<TARGET_OBJECTS:mlip_obj>
    $<TARGET_OBJECTS:plotters_obj>
    $<TARGET_OBJECTS:render3d_obj>
    $<$<OR:$<BOOL:${BUILD_WITH_CUDA}>,$<BOOL:${BUILD_WITH_HIP}>>:$<TARGET_OBJECTS:gpu_calculators_obj>>
)

target_link_libraries(correlation_lib PRIVATE readers_obj calculators_obj writers_obj mlip_obj plotters_obj render3d_obj miniz)
target_link_libraries(correlation_lib PUBLIC correlation_pdfgen)
if(CORRELATION_ENABLE_LIBTORCH AND Torch_FOUND)
    target_link_libraries(correlation_lib PRIVATE "${TORCH_LIBRARIES}")
endif()
if(TARGET Vulkan::Vulkan)
    target_link_libraries(correlation_lib PUBLIC Vulkan::Vulkan)
endif()
if(BUILD_WITH_CUDA OR BUILD_WITH_HIP)
    target_link_libraries(correlation_lib PRIVATE gpu_calculators_obj)
endif()

# Include directories
target_include_directories(correlation_lib PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

target_compile_definitions(correlation_lib PUBLIC
    CORRELATION_VERSION_STRING="${PROJECT_VERSION}"
)

target_compile_definitions(correlation_lib PUBLIC _PSTL_PAR_BACKEND_TBB)
if(BUILD_WITH_HDF5)
    target_compile_definitions(correlation_lib PUBLIC CORRELATION_USE_HDF5)
endif()
if(BUILD_WITH_ARROW)
    target_compile_definitions(correlation_lib PUBLIC CORRELATION_USE_ARROW)
endif()

target_link_libraries(correlation_lib PUBLIC correlation_config correlation_simd_options correlation_linker_options correlation_fft voro++ correlation_spglib)

# Pybind11 creates a shared module and requires PIC (handled globally via CMAKE_POSITION_INDEPENDENT_CODE ON)

target_link_libraries(correlation_lib PUBLIC TBB::tbb)
target_link_libraries(correlation_lib PRIVATE TBB::tbbmalloc)
if(TARGET Threads::Threads)
    target_link_libraries(correlation_lib PUBLIC Threads::Threads)
endif()
if(BUILD_WITH_HDF5)
    target_link_libraries(correlation_lib PUBLIC HighFive HDF5::HDF5 HDF5::HDF5_HL)
endif()
if(BUILD_WITH_ARROW)
    target_link_libraries(correlation_lib PUBLIC arrow_shared parquet_shared)
endif()
if(BUILD_WITH_CUDA)
    target_link_libraries(correlation_lib PUBLIC CUDA::cudart)
    set_target_properties(correlation_lib PROPERTIES CUDA_STANDARD 20)
endif()

# Inverse modeling / incremental RMC library (decoupled from Slint UI)
add_library(correlation_inverse STATIC
    inverse/state/MutableCell.cpp
    inverse/state/CellList.cpp
    inverse/state/BondedNeighborList.cpp
    inverse/state/RandomBoxPacker.cpp
    inverse/constraints/MinDistanceConstraint.cpp
    inverse/constraints/CoordinationConstraint.cpp
    inverse/observables/IncrementalPDF.cpp
    inverse/observables/IncrementalPAD.cpp
    inverse/observables/IncrementalSQ.cpp
    inverse/observables/IncrementalXRD.cpp
    inverse/io/TargetCurveLoader.cpp
    inverse/engine/RMCReplica.cpp
    inverse/engine/ParallelTemperingRunner.cpp
)
target_include_directories(correlation_inverse PUBLIC
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)
target_link_libraries(correlation_inverse PUBLIC
    correlation_lib
    correlation_config
    correlation_simd_options
    correlation_linker_options
)
if(BUILD_WITH_HIP)
    set_target_properties(correlation_lib PROPERTIES HIP_STANDARD 20)
endif()

#------------------------------------------------------------------
# Application Services (Headless & GUI)
#------------------------------------------------------------------
# Headless Application Services as an OBJECT library (shared across GUI, CLI, and tests)
add_library(app_services_obj OBJECT
    app/services/AnalysisDispatcher.cpp
    app/services/BondCutoffService.cpp
    app/services/PhysicsService.cpp
    app/services/TrajectoryLoader.cpp
    app/services/PresetManager.cpp
    app/services/DomainPresetRegistry.cpp
    app/services/UpdateChecker.cpp
    app/services/ValidationRuleService.cpp
    app/core/SettingsManager.cpp
    app/formatters/BondCutoffMapper.cpp
    app/formatters/HubPlotAdapter.cpp
    app/formatters/PipelineTablePlotAdapter.cpp
    app/formatters/PlotExportService.cpp
)
target_include_directories(app_services_obj PUBLIC
    ${PROJECT_SOURCE_DIR}/include
)
target_link_libraries(app_services_obj PUBLIC
    correlation_lib
    correlation_simd_options
)

#------------------------------------------------------------------
# Executable Target (correlation)
#------------------------------------------------------------------
if(BUILD_GUI)
    # GUI ViewModels & Controllers compiled once
    add_library(app_gui_obj OBJECT
        app/core/AppController.cpp
        app/core/AppControllerCallbacks.cpp
        app/core/AppController3DCallbacks.cpp
        app/core/AppControllerCalculators.cpp
        app/viewmodel/BondCutoffController.cpp
        app/viewmodel/PhaseExportManager.cpp
        app/viewmodel/TrajectoryExportManager.cpp
        app/viewmodel/PhaseSearchService.cpp
        app/viewmodel/phase/PhaseDeformationDescriptors.cpp
        app/viewmodel/phase/PhaseDescriptorEngine.cpp
        app/viewmodel/phase/PhaseVisualsAndTelemetry.cpp
        app/viewmodel/phase/PhaseWorkerLoop.cpp
        app/viewmodel/PlotController.cpp
        app/viewmodel/plot/PlotCatalogDiagnostics.cpp
        app/viewmodel/plot/PlotInteractionAndExport.cpp
        app/viewmodel/plot/PlotSettingsAndPeaks.cpp
        app/viewmodel/PlotExportManager.cpp
        app/viewmodel/PlotMarkerManager.cpp
        app/viewmodel/PlotRenderPipeline.cpp
        app/viewmodel/PlotViewportNavigator.cpp
        app/viewmodel/OnboardingController.cpp
        app/viewmodel/PipelineController.cpp
        app/viewmodel/PresetController.cpp
        app/viewmodel/RMCController.cpp
        app/viewmodel/HubController.cpp
        app/viewmodel/Structure3DController.cpp
        app/viewmodel/structure3d/Structure3DCamera.cpp
        app/viewmodel/structure3d/Structure3DInspection.cpp
        app/viewmodel/structure3d/Structure3DMeasurement.cpp
        app/viewmodel/structure3d/Structure3DOverlays.cpp
        app/viewmodel/structure3d/Structure3DPhaseBridge.cpp
        app/viewmodel/structure3d/Structure3DPlayback.cpp
        app/viewmodel/structure3d/Structure3DRenderStudio.cpp
        app/viewmodel/structure3d/Structure3DSnapshotExport.cpp
        app/viewmodel/structure3d/Structure3DStyling.cpp
        app/viewmodel/Structure3DRenderPipeline.cpp
        app/services/AnalysisRunner.cpp
        app/services/FileIOHandler.cpp
        app/services/InputValidator.cpp
        app/services/OptionsResetService.cpp
        app/services/OptionsSyncService.cpp
        app/formatters/PlotSeriesManager.cpp
        app/formatters/PlotTableFormatter.cpp
    )
    target_include_directories(app_gui_obj PUBLIC
        ${PROJECT_SOURCE_DIR}/include
        ${CMAKE_CURRENT_BINARY_DIR}
    )
    target_link_libraries(app_gui_obj PUBLIC
        correlation_lib
        correlation_inverse
        app_services_obj
        Slint::Slint
        nfd
        miniz
        correlation_simd_options
    )
    set_property(TARGET app_gui_obj PROPERTY SLINT_EMBED_RESOURCES "embed-files")
    slint_target_sources(app_gui_obj
        ../ui/AppWindow.slint
        COMPILATION_UNITS ${CORRELATION_SLINT_COMPILATION_UNITS}
        LIBRARY_PATHS material=${CMAKE_CURRENT_SOURCE_DIR}/../ui/material/material.slint
    )
    if(CORRELATION_ENABLE_PCH AND NOT ENABLE_CLANG_TIDY)
        target_precompile_headers(app_gui_obj PRIVATE
            "${CMAKE_CURRENT_BINARY_DIR}/AppWindow.h"
        )
    endif()

    set(CORRELATION_SOURCES
        main.cpp
    )

    if (WIN32)
        list(APPEND CORRELATION_SOURCES "${PROJECT_BINARY_DIR}/packaging/resource.rc")
        add_executable(correlation WIN32 ${CORRELATION_SOURCES})
    else()
        add_executable(correlation ${CORRELATION_SOURCES})
    endif()

    set(CORRELATION_LIBS
        "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
        app_services_obj
        app_gui_obj
        Slint::Slint
        nfd
    )

    target_link_libraries(correlation PRIVATE correlation_simd_options)

    if (WIN32)
        list(APPEND CORRELATION_LIBS Imm32 Comctl32 dwrite propsys opengl32 dwmapi uxtheme wininet Shell32)
    endif()

    target_link_libraries(correlation PRIVATE ${CORRELATION_LIBS})

    # Link platform-specific deps required by a statically-built Slint
    link_slint_platform_deps(correlation)

    if (WIN32)
        target_include_directories(correlation PRIVATE ${PROJECT_SOURCE_DIR})
    endif()

    # Copy DLLs to the executable directory on Windows
    bundle_windows_dlls(correlation)
    install_windows_dlls(correlation ${CMAKE_INSTALL_BINDIR})

    if(BUILD_WITH_CUDA)
        set_target_properties(correlation PROPERTIES CUDA_STANDARD 20)
    endif()
    if(BUILD_WITH_HIP)
        set_target_properties(correlation PROPERTIES HIP_STANDARD 20)
    endif()
endif()

#------------------------------------------------------------------
# CLI Parser & Executable Target (disabled for WebAssembly builds)
#------------------------------------------------------------------
if(NOT (EMSCRIPTEN OR BUILD_WASM))
    # CLI Parser (OBJECT library — shared with tests)
    add_library(cli_parser_obj OBJECT
        cli/CliParser.cpp
        cli/BuildCommand.cpp
        cli/ConvertCommand.cpp
        cli/DeckCommand.cpp
        cli/Phase2Commands.cpp
        cli/SymmetryCommand.cpp
        cli/EosCommand.cpp
        cli/WorkFunctionCommand.cpp
        cli/ClosedLoopCommands.cpp
    )
    target_include_directories(cli_parser_obj PUBLIC
        ${PROJECT_SOURCE_DIR}/include
    )
    target_link_libraries(cli_parser_obj PUBLIC correlation_config correlation_simd_options CLI11::CLI11)

    # CLI Executable Target (correlation-cli) — no GUI dependency
    add_executable(correlation-cli
        cli/main_cli.cpp
    )
    target_link_libraries(correlation-cli PRIVATE
        "$<LINK_LIBRARY:WHOLE_ARCHIVE,correlation_lib>"
        cli_parser_obj
        app_services_obj
        correlation_simd_options
    )
    target_include_directories(correlation-cli PRIVATE
        ${PROJECT_SOURCE_DIR}/include
    )
    target_compile_definitions(correlation-cli PRIVATE _USE_MATH_DEFINES)
    bundle_windows_dlls(correlation-cli)
    install(TARGETS correlation-cli RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT correlation)

    if(BUILD_WITH_CUDA)
        set_target_properties(correlation-cli PROPERTIES CUDA_STANDARD 20)
    endif()
    if(BUILD_WITH_HIP)
        set_target_properties(correlation-cli PROPERTIES HIP_STANDARD 20)
    endif()
endif()

#------------------------------------------------------------------
# Strict warning policy for first-party targets
#------------------------------------------------------------------
correlation_enable_warnings(
    readers_obj calculators_obj writers_obj mlip_obj plotters_obj render3d_obj
    app_services_obj cli_parser_obj correlation_lib correlation_inverse correlation-cli)

# Suppress shadow warnings on Slint-generated AppWindow C++ code by omitting -Wshadow
if(TARGET app_gui_obj)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
        target_compile_options(app_gui_obj PRIVATE -Wall -Wextra -Wpedantic)
    elseif(MSVC)
        target_compile_options(app_gui_obj PRIVATE /W4 /external:W0 /wd4324 /wd4458)
    endif()
endif()

#------------------------------------------------------------------
# Language & Platform Bindings (Python / WebAssembly)
#------------------------------------------------------------------
if(BUILD_PYTHON_BINDINGS OR EMSCRIPTEN OR BUILD_WASM)
    add_subdirectory(bindings)
endif()
