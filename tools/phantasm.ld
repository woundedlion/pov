/** @file phantasm.ld
 * @brief Phantasm firmware memory regions and section placement.
 * ============================================================================
 * Custom Teensy 4.0 linker script for the Phantasm environments.
 * FORKED FROM: framework-arduinoteensy 1.162.0
 *
 * FLASH routing covers the generated hot and warm code layouts, cold
 * libraries and effect factories, const rodata, spawn-time init, cold-attribute
 * and hot-leaf sections, cold constructors/destructors and mesh builders, and
 * framework one-time setup.
 * Libgcc arithmetic helpers use cached flash, retaining ITCM capacity.
 * The Teensy core USB/serial stack and one-time setup objects also use flash.
 * .fini is placed explicitly. Function/data sections allow individual matches
 * before the ITCM catch-all; _etext and _itcm_block_count exclude .ARM.exidx.
 *
 * tests/check_linker_patches.cmake pins the fork version and selected library,
 * factory and rodata routes. A framework update requires comparing the full
 * script against the new stock imxrt1062.ld and preserving all routing rules.
 * ============================================================================ */
MEMORY
{
	ITCM (rwx):  ORIGIN = 0x00000000, LENGTH = 512K
	DTCM (rwx):  ORIGIN = 0x20000000, LENGTH = 512K
	RAM (rwx):   ORIGIN = 0x20200000, LENGTH = 512K
	FLASH (rwx): ORIGIN = 0x60000000, LENGTH = 1984K
}

ENTRY(ImageVectorTable)

SECTIONS
{
	.text.headers : {
		KEEP(*(.flashconfig))
		FILL(0xFF)
		. = ORIGIN(FLASH) + 0x1000;
		KEEP(*(.ivt))
		KEEP(*(.bootdata))
		. = ALIGN(1024);
	} > FLASH

	.text.code : {
		KEEP(*(.startup))
		*(.flashmem*)
		/* Startup and topology/control sections. */
		*(.text.startup*)
		*(.text._ZN6Solids12SolidBuilder*)
		*(.text._ZN7MeshOps5cloneI8PolyMeshE*)
		*(.text._ZN8TimelineC*Ev*)
		*(.text._ZN8TimelineD*Ev*)
		*(.text._ZN8Timeline14destroy_eventsEv*)
		/* Hot flash code and the library code it calls, in the instruction-cache
		 * order tools/teensy_hot_layout.py plans from a probe link. */
		. = ALIGN(32);
		hs_hot_layout_start = .;
		INCLUDE phantasm_hot_layout.ld
		hs_hot_layout_end = .;
		/* Column-rate code outside every hot set, ahead of all per-frame and
		 * cold code. */
		INCLUDE phantasm_warm_layout.ld
		/* Libraries and factories use flash. */
		*libm.a:*(.text .text.*)
		*libc_nano.a:*(.text .text.*)
		*libstdc++_nano.a:*(.text .text.*)
		*libg_nano.a:*(.text .text.*)
		*libgcc.a:*(.text .text.*)
		*(.text.*construct_effect*)
		/* Effect spawn-time setup: init(). */
		*(.text._ZN*4initEv)
		/* HS_FLASH_MEMBER (attribute cold) sections. */
		*(.text.unlikely*)
		/* Column-rate routes; the warm layout relocates their probe sections. */
		hs_hot_layout_column_start = .;
		/* Selectively optimized hot leaves intentionally executed from cache. */
		*(.text.hot*)
		/* Out-of-line HyperLattice column dispatch. */
		*(.text._ZZN4Scan6Shader12draw_columnsI*HyperLattice*ENKUliE_clEi*)
		/* Authored topology specializations execute from cached flash. */
		*(.text.*Authored*)
		*(.text.*Involution*)
		/* Scans pulled back through moving world stages. */
		*(.text.*MappedPixels*)
		*(.text.*PulledBackShape*)
		*(.text.*PulledBackPixel*)
		*(.text.*PulledBackSink*)
		*(.text.*StretchedShape*)
		*(.text.*MobiusPullback*)
		*(.text._ZNK3SDF12PreparedFace8distanceILb1EEEvRKN4math6VectorERNS_14DistanceResultEf)
		/* HS_LATE_FLASH_MEMBER code. */
		*(.text.late*)
		hs_hot_layout_column_end = .;
		/* Sections without source-level cold annotations: generated ctors
		 * (Animation graph nodes, PolyMesh). */
		*(.text._ZN9Animation*C1E*)
		*(.text._ZN9Animation*C2E*)
		*(.text._ZN8PolyMeshC1E*)
		*(.text._ZN8PolyMeshC2E*)
		/* Teardown-only destructors use flash; no pattern may match a
		 * destructor that runs per frame. */
		*(.text._ZN9Animation*D0Ev*)
		*(.text._ZN9Animation*D1Ev*)
		*(.text._ZN9Animation*D2Ev*)
		*(.text._ZN8PolyMeshD0Ev*)
		*(.text._ZN8PolyMeshD1Ev*)
		*(.text._ZN8PolyMeshD2Ev*)
		*(.text._ZN7PersistI*D0Ev*)
		*(.text._ZN7PersistI*D1Ev*)
		*(.text._ZN7PersistI*D2Ev*)
		*(.text._ZN*ILi288ELi144E*ED[012]Ev*)
		/* Preset/geometry builders: sort instantiations from
		 * classify_faces_impl and compile_hankin inner lambdas (stored draw
		 * callbacks must not be defined inside them), CompiledHankin, and
		 * timeline event construction. */
		*(.text.*classify_faces_impl*)
		*(.text.*compile_hankin*)
		*(.text._ZN14CompiledHankin*)
		*(.text._ZN8Timeline7add_getI*)
		*(.text._ZZN8Timeline7add_getI*)
		/* OpLeg scheduling and mesh build sections: timeline construction,
		 * mesh move assignment. MeshState move
		 * assignment also runs during per-frame compilation. */
		*(.text._ZN8Timeline3addIN9Animation*)
		*(.text._ZNO9Animation13AnimationBaseINS_5OpLeg*)
		*(.text._ZN9MeshStateaSEOS_*)
		/* Per-frame animation state updates and orientation path preparation. */
		*(.text._ZN9Animation6MotionI*4stepER6Canvas)
		*(.text._ZNK9Animation6MotionI*10path_frameEf)
		*(.text._ZN9Animation8RotationI*4stepER6Canvas)
		*(.text._ZN9Animation10RandomWalkI*4stepER6Canvas)
		*(.text._ZN9Animation26PausableParamAnimationBaseI*4stepER6Canvas)
		*(.text._ZN9Animation14MobiusWarpBaseI*4stepER6Canvas)
		*(.text._ZN9Animation18MobiusWarpEvolving4stepER6Canvas)
		*(.text._ZN9Animation6Ripple4stepER6Canvas)
		*(.text._ZN9Animation9NoiseLoopI*4stepER6Canvas)
		*(.text._ZN9Animation8BallDropI*4stepER6Canvas)
		/* Per-face projection, edge setup and conservative vertical bounds. */
		*(.text._ZN3SDF4FaceC1E*)
		*(.text._ZN3SDF4FaceC2E*)
		/* Composed-effect arena state and temporal history initialization. */
		*(.text._ZN5Arena4makeIN8Pullback14ComposedEffectI*11StateLayoutI*)
		*(.text._ZN8Pullback14ComposedEffectI*11StateLayoutI*C1Ev)
		*(.text._ZN8Pullback14ComposedEffectI*11StateLayoutI*C2Ev)
		*(.text._ZN9Spacetime12FrameHistoryI*C1Ev)
		*(.text._ZN9Spacetime12FrameHistoryI*C2Ev)
		*(.text._ZN8Pullback18FrameIntervalStateI*C[12]Ev)
		hs_hot_layout_startup_ctors_start = .;
		*(.text._ZN8Pullback10FrameStateI*C[12]Ev)
		*(.text._ZN8Pullback10Modulation8PreparedC[12]Ev)
		*(.text._ZN8Pullback10Modulation9ResourcesILb[01]EEC[12]Ev)
		*(.text._ZN8Pullback21OptionalPaletteLabLutILb1ELi64EEC[12]Ev)
		*(.text._ZN8Pullback22OptionalHueRotationLutILb1EEC[12]Ev)
		*(.text._ZN8Pullback15SphereAnimation12RadialTablesC[12]Ev)
		*(.text._ZN8Pullback15SphereAnimation11RippleStateC[12]Ev)
		*(.text._ZN8Pullback14ComposedDetail14ParameterBlockI*C[12]Ev)
		*(.text._ZN8Pullback14ComposedDetail25ResourceModulationHistoryI*C[12]Ev)
		*(.text._ZN8Pullback14ComposedDetail13ResourceFrameI*C[12]Ev)
		*(.text._ZN8Pullback5Color24TemporalPaletteResourcesC[12]Ev)
		*(.text._ZN8Pullback5Color21PaletteMappingWeightsC[12]Ev)
		*(.text._ZN8Pullback16OuterCameraNoiseILb1EEC[12]Ev)
		*(.text._ZN8Pullback19ProjectionWalkNoiseILb1EEC[12]Ev)
		*(.text._ZN7Pattern15SphereBakeCacheI*C[12]Ev)
		*(.text._ZN20HueRotationGamutMaskC[12]Ev)
		*(.text._ZNSt5arrayI5PixelLj1024EEC[12]Ev)
		*(.text._ZNSt5arrayI20PaletteRgbHueLutImplILb0EELj2EEC[12]Ev)
		*(.text._ZN6Filter6Screen19DirectAntiAliasSinkILi288ELi144EEC[12]Ev)
		*(.text._ZN4math11OrientationILi4EEC[12]Ev)
		*(.text._ZN4math11OrientationILi16EEC[12]Ev)
		hs_hot_layout_startup_ctors_end = .;
		*(.text._ZN13PaletteCyclerC[12]Ev)
		*(.text._ZN8Pullback16OuterCameraStateILb1EEC[12]Ev)
		*(.text._ZN5Arena10allocate_nI8ParamDefEEPT_j)
		*(.text._ZN9ParamHost21use_parameter_storageEP8ParamDefj)
		/* MindSplatter startup raster specializations. */
		hs_hot_layout_startup_raster_start = .;
		*(.text._ZN4PlotL9rasterizeILi288ELi144E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)
		*(.text._ZN4Plot14ParticleSystem9draw_implILi288ELi144E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)
		*(.text._ZZN4Plot14ParticleSystem12sample_trailILi3ELb1E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)
		hs_hot_layout_startup_raster_end = .;
		/* Half-edge topology construction: the edge-record sort family and
		 * mesh normalize also serve per-frame truncate/expand sweeps. */
		*(.text.*HalfEdgePairRecord*)
		*(.text._ZN7MeshOpsL9normalizeI*)
		/* inplace_function invokers for stored Canvas& and ParticleSystem&
		 * callbacks can run for multiple events or emitters per frame.
		 * The per-pixel path uses FunctionRef, a distinct type. */
		*(.text._ZZN6teensy23inplace_function_detail6vtableIvJR6Canvas*)
		*(.text._ZZN6teensy23inplace_function_detail6vtableIvJRN9Animation14ParticleSystem*)
		/* Teensy core USB/serial stack, one-time pin/PWM/RTC/temperature
		 * setup, and the SPI library (the LED DMA driver drives LPSPI4
		 * registers directly after SPI.begin()). */
		*libFrameworkArduino.a:usb.c.o(.text .text.*)
		*libFrameworkArduino.a:usb_serial.c.o(.text .text.*)
		*libFrameworkArduino.a:usb_desc.c.o(.text .text.*)
		*libFrameworkArduino.a:usb_inst.cpp.o(.text .text.*)
		*libFrameworkArduino.a:pwm.c.o(.text .text.*)
		*libFrameworkArduino.a:digital.c.o(.text .text.*)
		*libFrameworkArduino.a:tempmon.c.o(.text .text.*)
		*libFrameworkArduino.a:rtc.c.o(.text .text.*)
		*libFrameworkArduino.a:Print.cpp.o(.text .text.*)
		*libFrameworkArduino.a:nonstd.c.o(.text .text.*)
		*libFrameworkArduino.a:startup.c.o(.text.unused_interrupt_vector)
		*libFrameworkArduino.a:interrupt.c.o(.text.attachInterrupt)
		*libSPI.a:*(.text .text.*)
		/* Spawn, preset-change and palette-change templates: solid builders,
		 * vertex reconciliation and its sort, relax-bake hashing, palette
		 * recipe validation, timeline storage reset, preset switching,
		 * MindSplatter warp scheduling, mesh edge extraction, and the
		 * composed-effect projection-walk constructor with its two-vector
		 * make_rotation. */
		*(.text._ZN6Solids11to_polymesh*)
		*(.text._ZN6Solids9get_entry*)
		*(.text._ZN7MeshOps17relax_source_hash*)
		*(.text._ZZN7MeshOpsL18reconcile_vertices*)
		*(.text._ZSt*MeshOpsL18reconcile_vertices*)
		*(.text._ZN17GenerativePalette15validate_finite*)
		*(.text._ZN17GenerativePalette10axis_state*)
		*(.text._ZN17GenerativePalette6finite*)
		*(.text._ZNK17GenerativePalette16morph_compatible*)
		*(.text._ZN14PaletteRecipes7harmony*)
		*(.text._ZN8Timeline13reset_storage*)
		*(.text._ZN10PresetHost13change_preset*)
		*(.text._ZN12MindSplatterILi288ELi144EE13schedule_warp*)
		*(.text._ZN12MindSplatterILi288ELi144EE12perform_warp*)
		*(.text._ZN4Plot4Mesh13extract_edges*)
		*(.text._ZN4Plot4Mesh20for_each_unique_edge*)
		*(.text._ZN11ArenaVectorIN4math6Snorm3EE*)
		*(.text._ZN4math13make_rotationERKNS_6VectorES2_)
		*(.text._ZN8Pullback19ProjectionWalkStateILb1EEC*)
		*(.text.set_arm_clock)
		*(.text._ZN8SPIClass5beginEv)
		*(.text._ZN8SPIClass16beginTransactionE*)
		*(.text._ZN12POVSegmentedI*17configure_segmentEv)
		*(.text._ZN4math18init_geometry_lutsILi288ELi144EEEvv)
		*(.text.*construct_profiled*)
		*(.text._ZN2hs12CycleCounter8log_nodeE*)
		*(.text._ZN4math6detail15upsample_framesE*)
		*(.text._ZN8Pullback10Modulation20StationaryCubicNoise9curvature*)
		/* Frame bookkeeping. */
		*(.text._ZZN12POVSegmentedI*8run_showI*)
		*(.text.*ProfiledEffect*10draw_frameEv*)
		*(.text._ZN6Effect8set_clipE*)
		*(.text._ZN13IntervalTimer11beginCycles*)
		*(.text._ZN10DMAChannel5begin*)
		. = ALIGN(4);
		KEEP(*(.init))
		/* Placed explicitly: .fini matches no other output section, so the
		 * linker would orphan it into ITCM past .text.itcm, outside the boot
		 * copy's [_stext, _etext) range. */
		KEEP(*(.fini))
		__preinit_array_start = .;
		KEEP (*(.preinit_array))
		__preinit_array_end = .;
		__init_array_start = .;
		KEEP (*(.init_array))
		__init_array_end = .;
		. = ALIGN(4);
	} > FLASH

	.text.progmem : {
		*(.progmem*)
		/* Route all const rodata to flash instead of DTCM (RAM1). */
		*(SORT_BY_ALIGNMENT(SORT_BY_NAME(.rodata*)))
		*(.text._ZN8Pullback10Modulation22AnalyticAxialResources*)
		. = ALIGN(4);
	} > FLASH

	.text.itcm : {
		. = . + 32; /* MPU to trap NULL pointer deref */
		*(.fastrun)
		/* BZ reaction center refinement runs per pixel. */
		*(.text._ZN21ReactionDiffusionBaseI19BZReactionDiffusion*20refine_render_center*)
		*(.text*)
		. = ALIGN(16);
	} > ITCM  AT> FLASH

	/* Unwind tables to FLASH: the only .ARM.exidx left comes from the prebuilt
	 * libs whose .text we just moved to flash (engine/framework/FastLED build
	 * -fno-unwind-tables). Keeping exidx in ITCM while its .text is in flash
	 * overflows the R_ARM_PREL31 (±1 GB) relocation, so it must follow .text. */
	.ARM.exidx : {
		__exidx_start = .;
		*(.ARM.exidx* .ARM.extab.text* .gnu.linkonce.armexidx.*)
		__exidx_end = .;
	} > FLASH

	.data : {
		*(.endpoint_queue)
		*(SORT_BY_ALIGNMENT(SORT_BY_NAME(.data*)))
		KEEP(*(.vectorsram))
	} > DTCM  AT> FLASH

	.bss ALIGN(4) : {
		*(SORT_BY_ALIGNMENT(SORT_BY_NAME(.bss*)))
		*(SORT_BY_ALIGNMENT(SORT_BY_NAME(COMMON)))
		. = ALIGN(32);
		. = . + 32; /* MPU to trap stack overflow */
	} > DTCM

	.bss.dma (NOLOAD) : {
		*(.hab_log)
		*(.dmabuffers)
		. = ALIGN(32);
	} > RAM

	.text.csf : {
		FILL(0xFF)
		. = ALIGN(1024);
		KEEP(*(.csf))
		__text_csf_end = .;
	} > FLASH

	_stext = ADDR(.text.itcm);
	_etext = ADDR(.text.itcm) + SIZEOF(.text.itcm);
	_stextload = LOADADDR(.text.itcm);

	_sdata = ADDR(.data);
	_edata = ADDR(.data) + SIZEOF(.data);
	_sdataload = LOADADDR(.data);

	_sbss = ADDR(.bss);
	_ebss = ADDR(.bss) + SIZEOF(.bss);

	_heap_start = ADDR(.bss.dma) + SIZEOF(.bss.dma);
	_heap_end = ORIGIN(RAM) + LENGTH(RAM);

	_itcm_block_count = (SIZEOF(.text.itcm) + 0x7FFF) >> 15;
	_flexram_bank_config = 0xAAAAAAAA | ((1 << (_itcm_block_count * 2)) - 1);
	_estack = ORIGIN(DTCM) + ((16 - _itcm_block_count) << 15);

	_flashimagelen = __text_csf_end - ORIGIN(FLASH);
	_teensy_model_identifier = 0x24;

	.debug_info     0 : { *(.debug_info) }
	.debug_abbrev   0 : { *(.debug_abbrev) }
	.debug_line     0 : { *(.debug_line) }
	.debug_frame    0 : { *(.debug_frame) }
	.debug_str      0 : { *(.debug_str) }
	.debug_loc      0 : { *(.debug_loc) }

}
