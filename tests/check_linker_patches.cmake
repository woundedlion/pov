# Pin tools/phantasm.ld routing changes and the source Teensy framework release.
# -D args: SCRIPT (tools/phantasm.ld), PLATFORMIO_INI (platformio.ini).

# Match the top-level CMake policy version in script mode.
cmake_minimum_required(VERSION 3.29)

file(READ "${SCRIPT}" _script)
file(READ "${PLATFORMIO_INI}" _ini)

set(_missing "")

string(REGEX REPLACE "[;#][^\n]*" "" _ini "${_ini}")
if(_ini MATCHES "(^|\n)[ \t]*(platformio/)?framework-arduinoteensy@([^ \t\r\n]+)[ \t\r]*(\n|$)")
  set(_framework "${CMAKE_MATCH_3}")
  string(REGEX MATCH "FORKED FROM: framework-arduinoteensy ([^ \t\r\n]+)" _metadata "${_script}")
  if(NOT _metadata OR NOT CMAKE_MATCH_1 STREQUAL _framework)
    list(APPEND _missing
      "phantasm.ld does not declare FORKED FROM: framework-arduinoteensy ${_framework}, the release platformio.ini pins")
  endif()
else()
  list(APPEND _missing
    "platformio.ini pins no framework-arduinoteensy release to fork from")
endif()

string(REGEX REPLACE "/\\*[^*]*\\*+([^/*][^*]*\\*+)*/" "\n" _script "${_script}")

string(FIND "${_script}" ".text.code :" _code_at)
string(FIND "${_script}" ".text.progmem :" _progmem_at)
string(FIND "${_script}" ".text.itcm :" _itcm_at)

if(_code_at EQUAL -1 OR _progmem_at EQUAL -1 OR _itcm_at EQUAL -1)
  list(APPEND _missing
    "phantasm.ld no longer defines all of .text.code, .text.progmem, .text.itcm")
else()
  # .text.code, then .text.progmem, both before .text.itcm's *(.text*) catch-all.
  if(NOT _code_at LESS _progmem_at OR NOT _progmem_at LESS _itcm_at)
    list(APPEND _missing
      ".text.code, .text.progmem, .text.itcm are no longer in that order")
  endif()
  foreach(_section IN ITEMS ".text.code" ".text.progmem")
    if(NOT _script MATCHES "\\${_section} :[^}]*}[ \t]*> FLASH")
      list(APPEND _missing "${_section} is no longer routed to FLASH")
    endif()
  endforeach()

  # Cold library code and the per-effect factories leave ITCM.
  set(_flash_text
    "*libm.a:*(.text .text.*)"
    "*libc_nano.a:*(.text .text.*)"
    "*libstdc++_nano.a:*(.text .text.*)"
    "*libg_nano.a:*(.text .text.*)"
    "*libgcc.a:*(.text .text.*)"
    "*libFrameworkArduino.a:usb.c.o(.text .text.*)"
    "*libFrameworkArduino.a:usb_serial.c.o(.text .text.*)"
    "*(.text.*construct_effect*)"
    "*(.text.*construct_profiled*)"
    "*(.text._ZN8SPIClass16beginTransactionE*)"
    "*(.text._ZN2hs12CycleCounter8log_nodeE*)"
    "*(.text._ZN4math6detail15upsample_framesE*)"
    "*(.text._ZZN12POVSegmentedI*8run_showI*)"
    "*(.text.*ProfiledEffect*10draw_frameEv*)"
    "*(.text._ZN6Effect8set_clipE*)"
    "*(.text._ZN9Animation6MotionI*4stepER6Canvas)"
    "*(.text._ZNK9Animation6MotionI*10path_frameEf)"
    "*(.text._ZN9Animation8RotationI*4stepER6Canvas)"
    "*(.text._ZN9Animation10RandomWalkI*4stepER6Canvas)"
    "*(.text._ZN9Animation26PausableParamAnimationBaseI*4stepER6Canvas)"
    "*(.text._ZN9Animation14MobiusWarpBaseI*4stepER6Canvas)"
    "*(.text._ZN9Animation18MobiusWarpEvolving4stepER6Canvas)"
    "*(.text._ZN9Animation6Ripple4stepER6Canvas)"
    "*(.text._ZN9Animation9NoiseLoopI*4stepER6Canvas)"
    "*(.text._ZN9Animation8BallDropI*4stepER6Canvas)"
    "*(.text.*MappedPixels*)"
    "*(.text.*PulledBackShape*)"
    "*(.text.*PulledBackPixel*)"
    "*(.text.*PulledBackSink*)"
    "*(.text.*StretchedShape*)"
    "*(.text.*MobiusPullback*)"
    "*(.text._ZNK3SDF12PreparedFace8distanceILb1EEEvRKN4math6VectorERNS_14DistanceResultEf)"
    "*(.text._ZN3SDF4FaceC1E*)"
    "*(.text._ZN3SDF4FaceC2E*)"
    "*(.text._ZN5Arena4makeIN8Pullback14ComposedEffectI*11StateLayoutI*)"
    "*(.text._ZN8Pullback14ComposedEffectI*11StateLayoutI*C1Ev)"
    "*(.text._ZN8Pullback14ComposedEffectI*11StateLayoutI*C2Ev)"
    "*(.text._ZN9Spacetime12FrameHistoryI*C1Ev)"
    "*(.text._ZN9Spacetime12FrameHistoryI*C2Ev)"
    "*(.text._ZN13PaletteCyclerC[12]Ev)"
    "*(.text._ZN8Pullback16OuterCameraStateILb1EEC[12]Ev)"
    "*(.text._ZN5Arena10allocate_nI8ParamDefEEPT_j)"
    "*(.text._ZN8Pullback18FrameIntervalStateI*C[12]Ev)"
    "*(.text._ZN9ParamHost21use_parameter_storageEP8ParamDefj)"
    "*(.text._ZN12POVSegmentedI*17configure_segmentEv)"
    "*(.text._ZN4math18init_geometry_lutsILi288ELi144EEEvv)"
    "*(.text._ZN4PlotL9rasterizeILi288ELi144E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)"
    "*(.text._ZN4Plot14ParticleSystem9draw_implILi288ELi144E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)"
    "*(.text._ZZN4Plot14ParticleSystem12sample_trailILi3ELb1E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)"
    "*(.text._ZN8Pullback10FrameStateI*C[12]Ev)"
    "*(.text._ZN8Pullback10Modulation8PreparedC[12]Ev)"
    "*(.text._ZN8Pullback10Modulation9ResourcesILb[01]EEC[12]Ev)"
    "*(.text._ZN8Pullback21OptionalPaletteLabLutILb1ELi64EEC[12]Ev)"
    "*(.text._ZN8Pullback22OptionalHueRotationLutILb1EEC[12]Ev)"
    "*(.text._ZN8Pullback15SphereAnimation12RadialTablesC[12]Ev)"
    "*(.text._ZN8Pullback15SphereAnimation11RippleStateC[12]Ev)"
    "*(.text._ZN8Pullback14ComposedDetail14ParameterBlockI*C[12]Ev)"
    "*(.text._ZN8Pullback14ComposedDetail25ResourceModulationHistoryI*C[12]Ev)"
    "*(.text._ZN8Pullback14ComposedDetail13ResourceFrameI*C[12]Ev)"
    "*(.text._ZN8Pullback5Color24TemporalPaletteResourcesC[12]Ev)"
    "*(.text._ZN8Pullback5Color21PaletteMappingWeightsC[12]Ev)"
    "*(.text._ZN8Pullback16OuterCameraNoiseILb1EEC[12]Ev)"
    "*(.text._ZN8Pullback19ProjectionWalkNoiseILb1EEC[12]Ev)"
    "*(.text._ZN7Pattern15SphereBakeCacheI*C[12]Ev)"
    "*(.text._ZN20HueRotationGamutMaskC[12]Ev)"
    "*(.text._ZNSt5arrayI5PixelLj1024EEC[12]Ev)"
    "*(.text._ZNSt5arrayI20PaletteRgbHueLutImplILb0EELj2EEC[12]Ev)"
    "*(.text._ZN6Filter6Screen19DirectAntiAliasSinkILi288ELi144EEC[12]Ev)"
    "*(.text._ZN4math11OrientationILi4EEC[12]Ev)"
    "*(.text._ZN4math11OrientationILi16EEC[12]Ev)")
  foreach(_spec IN LISTS _flash_text)
    string(FIND "${_script}" "${_spec}" _spec_at)
    if(_spec_at LESS _code_at OR NOT _spec_at LESS _progmem_at)
      list(APPEND _missing "${_spec} is no longer routed by .text.code")
    endif()
  endforeach()

  set(_startup_ctors_first "*(.text._ZN8Pullback10FrameStateI*C[12]Ev)")
  set(_startup_ctors_last "*(.text._ZN4math11OrientationILi16EEC[12]Ev)")
  set(_startup_ctors_count 21)
  set(_startup_raster_first "*(.text._ZN4PlotL9rasterizeILi288ELi144E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)")
  set(_startup_raster_last "*(.text._ZZN4Plot14ParticleSystem12sample_trailILi3ELb1E*ZN12MindSplatterILi288ELi144EE19draw_particles_with*)")
  set(_startup_raster_count 3)
  set(_column_first "*(.text.hot*)")
  set(_column_last "*(.text._ZNK3SDF12PreparedFace8distanceILb1EEEvRKN4math6VectorERNS_14DistanceResultEf)")
  set(_column_count 11)
  foreach(_range IN ITEMS startup_ctors startup_raster column)
    string(REPLACE "_" " " _label "${_range}")
    string(FIND "${_script}" "hs_hot_layout_${_range}_start = .;" _start)
    string(FIND "${_script}" "hs_hot_layout_${_range}_end = .;" _end)
    string(FIND "${_script}" "${_${_range}_first}" _first)
    string(FIND "${_script}" "${_${_range}_last}" _last)
    if(_start LESS _code_at OR NOT _start LESS _first OR NOT _first LESS _last
        OR NOT _last LESS _end OR NOT _end LESS _progmem_at)
      list(APPEND _missing "${_label} range must enclose its routing block")
    else()
      math(EXPR _length "${_end} - ${_start}")
      string(SUBSTRING "${_script}" ${_start} ${_length} _block)
      string(REGEX MATCHALL "\\*\\([^\n]*\\)" _routes "${_block}")
      list(LENGTH _routes _count)
      if(NOT _count EQUAL _${_range}_count)
        list(APPEND _missing "${_label} range must contain exactly its routing block")
      endif()
    endif()
  endforeach()

  # The generated hot-code layout precedes every route it takes sections from.
  string(FIND "${_script}" "hs_hot_layout_start = .;" _layout_start)
  string(FIND "${_script}" "INCLUDE phantasm_hot_layout.ld" _layout_include)
  string(FIND "${_script}" "hs_hot_layout_end = .;" _layout_end)
  string(FIND "${_script}" "*libm.a:*(.text .text.*)" _libm_at)
  string(FIND "${_script}" "*(.text.unlikely*)" _cold_at)
  string(FIND "${_script}" "*(.text.hot*)" _hot_at)
  if(_layout_start LESS _code_at OR NOT _layout_start LESS _layout_include
      OR NOT _layout_include LESS _layout_end OR NOT _layout_end LESS _libm_at
      OR NOT _layout_end LESS _cold_at OR NOT _layout_end LESS _hot_at)
    list(APPEND _missing
      "the hot-code layout INCLUDE must sit in .text.code before the library, cold and hot routes")
  endif()

  # Warm and late code follow the hot layout, ahead of the library routes and
  # the column range whose sections the warm layout relocates.
  string(FIND "${_script}" "INCLUDE phantasm_warm_layout.ld" _warm_include)
  string(FIND "${_script}" "*(.text.late*)" _late_at)
  string(FIND "${_script}" "hs_hot_layout_column_start = .;" _column_start)
  if(NOT _layout_end LESS _warm_include OR NOT _warm_include LESS _late_at
      OR NOT _late_at LESS _libm_at OR NOT _late_at LESS _column_start)
    list(APPEND _missing
      "the warm-code layout INCLUDE and *(.text.late*) must follow the hot-code layout, before the library and column routes")
  endif()

  # Const rodata leaves DTCM.
  set(_rodata "*(SORT_BY_ALIGNMENT(SORT_BY_NAME(.rodata*)))")
  string(FIND "${_script}" "${_rodata}" _rodata_at)
  if(_rodata_at LESS _progmem_at OR NOT _rodata_at LESS _itcm_at)
    list(APPEND _missing "${_rodata} is no longer routed by .text.progmem")
  endif()
endif()

# .data must not also claim the .rodata that .text.progmem routes to flash.
if(_script MATCHES "\\.data :[^}]*}")
  string(FIND "${CMAKE_MATCH_0}" ".rodata" _rodata_in_data)
  if(NOT _rodata_in_data EQUAL -1)
    list(APPEND _missing ".data claims .rodata back from .text.progmem")
  endif()
else()
  list(APPEND _missing "phantasm.ld no longer defines a .data output section")
endif()

if(_missing)
  string(REPLACE ";" "\n  - " _report "${_missing}")
  message(FATAL_ERROR
    "${SCRIPT} has drifted from the stock script it forks:\n  - "
    "${_report}\n"
    "Re-derive it from framework-arduinoteensy's cores/teensy4/imxrt1062.ld, "
    "re-apply the routing changes its header records, and update the FORKED "
    "FROM line.")
endif()

message(STATUS "phantasm.ld: fork base, routing changes and hot-code layout present")
