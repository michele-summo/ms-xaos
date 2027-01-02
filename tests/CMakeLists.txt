# Regression tests for the SFFE formula parser and the fractal iteration loops.
#
# Everything here builds without Qt, so the tests run without linking the GUI.
#
# Each suite is built once per precision the tree can produce: XAOS_PRECISION is
# what the main binary uses, XAOS_EXTRA_PRECISIONS adds the ones only a second
# binary is built at (the quad build). Numeric code that is correct at 64 bits
# of mantissa is not automatically correct at 113 -- the constants, the
# tolerances and the branch cuts all move -- so the precision the quad binary
# ships is covered by its own run rather than assumed from the default one.
set(XAOS_TEST_PRECISIONS ${XAOS_PRECISION} ${XAOS_EXTRA_PRECISIONS})

# What a test script puts before a program that was built, to start it: nothing,
# or what runs the programs of another system here (Wine, for a build for
# Windows made on Linux). add_test does this by itself only for its own command.
set(XAOS_TEST_RUN "")
if(CMAKE_CROSSCOMPILING_EMULATOR)
   set(XAOS_TEST_RUN "${CMAKE_CROSSCOMPILING_EMULATOR};")
endif()

# Keep in sync with the case table in sffe_test.cpp; the sffe_case_count test
# fails with instructions if the two drift apart.
set(SFFE_TEST_CASE_COUNT 194)
math(EXPR SFFE_TEST_LAST_CASE "${SFFE_TEST_CASE_COUNT} - 1")

# MinGW hides M_PI behind _USE_MATH_DEFINES when compiling to a strict standard.
# SFFE_CMPLX_GSL picks the complex backend the shipped binaries use.
set(XAOS_TEST_DEFS _USE_MATH_DEFINES USE_SFFE SFFE_CMPLX_GSL)

set(SFFE_SOURCES
   ${CMAKE_SOURCE_DIR}/src/sffe/sffe.cpp
   ${CMAKE_SOURCE_DIR}/src/sffe/sffe_cmplx_gsl.cpp
   ${CMAKE_SOURCE_DIR}/src/sffe/gsl_complex_math.c
   ${CMAKE_SOURCE_DIR}/src/util/xstring.cpp
)

# Builds one test executable, with the boilerplate every target here repeats:
# no Qt (so moc and rcc have nothing to do), the shared defines plus the
# precision under test, and libquadmath when that precision needs it.
function(xaos_add_test_binary target precision)
   add_executable(${target} ${ARGN})
   set_target_properties(${target} PROPERTIES AUTOMOC OFF AUTORCC OFF)
   target_compile_definitions(${target} PRIVATE ${XAOS_TEST_DEFS} ${precision})
   if(precision STREQUAL "USE_FLOAT128")
      target_link_libraries(${target} quadmath)
   endif()
endfunction()

# The mantissa width of long double, which the recorded engine checksums for
# USE_LONG_DOUBLE depend on (see engine_ref below). Checked by compiling rather
# than by running, so that it works when cross-compiling too.
include(CheckCXXSourceCompiles)
set(XAOS_LDBL_BITS "")
foreach(bits 64 53 113)
   check_cxx_source_compiles("
      #include <cfloat>
      static_assert(LDBL_MANT_DIG == ${bits}, \"\");
      int main() { return 0; }"
      XAOS_LDBL_IS_${bits})
   if(XAOS_LDBL_IS_${bits})
      set(XAOS_LDBL_BITS ${bits})
      break()
   endif()
endforeach()

foreach(prec ${XAOS_TEST_PRECISIONS})
   string(TOLOWER ${prec} suffix)

   # --- the formula parser -------------------------------------------------
   xaos_add_test_binary(sffe_test_${suffix} ${prec}
                        sffe_test.cpp ${SFFE_SOURCES})

   add_test(NAME sffe_case_count_${suffix}
            COMMAND sffe_test_${suffix} --expect-count ${SFFE_TEST_CASE_COUNT})

   # One CTest test per case: a case that segfaults is then reported on its own
   # rather than aborting the rest of the run.
   foreach(i RANGE ${SFFE_TEST_LAST_CASE})
      add_test(NAME sffe_case_${i}_${suffix}
               COMMAND sffe_test_${suffix} --case ${i})
   endforeach()

   # The same cases again with SFFE_DEVEL on, which is what a debug build of
   # XaoS compiles. It adds tracing code to the parser that the normal build
   # never runs, and that code has crashed on its own before now. One aggregate
   # run is enough: it stops at the first case that fails.
   xaos_add_test_binary(sffe_test_devel_${suffix} ${prec}
                        sffe_test.cpp ${SFFE_SOURCES})
   target_compile_definitions(sffe_test_devel_${suffix} PRIVATE SFFE_DEVEL)
   add_test(NAME sffe_devel_build_${suffix} COMMAND sffe_test_devel_${suffix})

   # The parser has to evaluate at the precision it was built for, which is
   # not covered by the cases above: those compare against values a double
   # holds exactly, so they passed just as well when everything underneath ran
   # in double.
   xaos_add_test_binary(sffe_precision_${suffix} ${prec}
                        sffe_precision.cpp ${SFFE_SOURCES})
   add_test(NAME sffe_precision_${suffix} COMMAND sffe_precision_${suffix})

   # (this loop is per precision; the save/load check below is not, since it
   #  drives the built binary rather than compiling anything of its own)

   # How accurate gamma and lambertw are, which the case table cannot say:
   # those cases compare against values a double holds, so an implementation
   # capped at fifteen digits passes them at every precision.
   xaos_add_test_binary(special_functions_${suffix} ${prec}
                        special_functions.cpp ${SFFE_SOURCES})
   add_test(NAME special_functions_${suffix}
            COMMAND special_functions_${suffix})

   # randsc: coherent noise over the point, and the properties that make it
   # worth having rather than a plain hash.
   xaos_add_test_binary(randsc_${suffix} ${prec} randsc_test.cpp ${SFFE_SOURCES})
   add_test(NAME randsc_${suffix} COMMAND randsc_${suffix})

   # What the noise costs. Not nanoseconds, which would assert which machine
   # the suite is running on, but the marginal cost of a degradation counted in
   # multiplications -- flat if the size is carried from pass to pass, several
   # times larger and growing if it is raised to a power.
   xaos_add_test_binary(randsc_speed_${suffix} ${prec} randsc_speed.cpp
                        ${SFFE_SOURCES})
   add_test(NAME randsc_speed_${suffix} COMMAND randsc_speed_${suffix})

   # The help window's function list is a second copy of the parser's table,
   # and a second copy drifts. This compares them -- and the pictures of the
   # Tilings tab, kept in the source tree, with what randsctile draws now.
   xaos_add_test_binary(formula_help_${suffix} ${prec}
                        formula_help_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui/formulahelp_data.cpp
                        ${SFFE_SOURCES})
   target_include_directories(formula_help_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/ui
                                      ${CMAKE_SOURCE_DIR}/tools)
   target_compile_definitions(formula_help_${suffix}
                              PRIVATE XAOS_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
   add_test(NAME formula_help_${suffix} COMMAND formula_help_${suffix})

   # The line under the formula bar reads half-written text and says which
   # call the cursor is in. The walk over that text is where it can go wrong.
   xaos_add_test_binary(formula_hint_${suffix} ${prec}
                        formula_hint_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui/formulahint.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui/formulahelp_data.cpp)
   target_include_directories(formula_hint_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/ui)
   add_test(NAME formula_hint_${suffix} COMMAND formula_hint_${suffix})

   # The Utilities tab writes formulas at random, and a formula it hands out
   # has to be one the parser takes and the polynomial it looks like.
   xaos_add_test_binary(formula_poly_${suffix} ${prec}
                        formula_poly_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui/formulapoly.cpp
                        ${SFFE_SOURCES})
   target_include_directories(formula_poly_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/ui)
   add_test(NAME formula_poly_${suffix} COMMAND formula_poly_${suffix})

   # --- overlays over the image --------------------------------------------
   # The status bar and the messages are drawn into the fractal image, so what
   # they cover has to be saved and put back. Where it is saved matters: the
   # second frame buffer is what the zoom engine reuses.
   xaos_add_test_binary(wstack_test_${suffix} ${prec}
                        wstack_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui-hlp/wstack.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/image.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/palette.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/random.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/xerror.cpp)
   add_test(NAME wstack_${suffix} COMMAND wstack_test_${suffix})

   # --- the undo history ---------------------------------------------------
   # Undo and redo move one step along the states recorded, whatever was
   # recorded in between, and a state recorded twice is one step.
   xaos_add_test_binary(undo_test_${suffix} ${prec}
                        undo_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui-hlp/undo.cpp)
   add_test(NAME undo_${suffix} COMMAND undo_test_${suffix})

   # --- the View dialog's tools --------------------------------------------
   # Turning by slices comes round to a whole turn exactly, and centering on
   # an axis leaves the origin in the middle of the picture as it is drawn.
   xaos_add_test_binary(viewtools_test_${suffix} ${prec}
                        viewtools_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/ui-hlp/viewtools.cpp)
   add_test(NAME viewtools_${suffix} COMMAND viewtools_test_${suffix})

   # --- saved positions ----------------------------------------------------
   # A position survives a save/load round trip only if the text it is written
   # as carries every digit number_t holds, which is a per-precision property.
   xaos_add_test_binary(number_roundtrip_${suffix} ${prec}
                        number_roundtrip.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/xstring.cpp)
   add_test(NAME number_roundtrip_${suffix} COMMAND number_roundtrip_${suffix})

   # --- the ways a palette can be made --------------------------------------
   # An algorithm and a seed are all a saved position records of its colours,
   # so the pair has to give back the same palette every time.
   xaos_add_test_binary(palette_${suffix} ${prec} palette_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/palette.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/random.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/xstring.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/xerror.cpp)
   add_test(NAME palette_${suffix} COMMAND palette_${suffix})

   # --- adaptive antialiasing: where the samples go and how they add up -----
   # The rounds of 16, 64 and 256 samples have to nest and stay stratified,
   # the same pixel has to get the same samples on every run, and a pixel is
   # taken up again exactly when its first-pass samples spread too far.
   xaos_add_test_binary(adaptive_${suffix} ${prec} adaptive_test.cpp)
   add_test(NAME adaptive_${suffix} COMMAND adaptive_${suffix})

   # --- the history of z a user formula reaches back into -------------------
   # p1 is the previous z, p9999 the one nine thousand back. Kept in a ring
   # now rather than shifted along, so the ring is compared with the shift it
   # replaced value by value.
   xaos_add_test_binary(phist_${suffix} ${prec} phist_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   add_test(NAME phist_${suffix} COMMAND phist_${suffix})

   # And the claim the ring was put there to make: that how far back a formula
   # reaches costs nothing. A ratio, so it says the same thing on any machine.
   xaos_add_test_binary(phist_speed_${suffix} ${prec} phist_speed.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   add_test(NAME phist_speed_${suffix} COMMAND phist_speed_${suffix})

   # --- the user formula, end to end ---------------------------------------
   # The only test that drives the loop a user formula is actually drawn by,
   # which is where the variables it may name are registered -- and where an
   # initialization naming one that is not gets thrown away in silence.
   xaos_add_test_binary(userformula_${suffix} ${prec}
                        userformula_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/formulas.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(userformula_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME userformula_${suffix} COMMAND userformula_${suffix})

   # --- the colour speed functions ----------------------------------------
   # The nine there were, unchanged to the bit; the four added doing what they
   # are for; and a value past an int landing in the palette cycle.
   xaos_add_test_binary(colorfun_${suffix} ${prec}
                        colorfun_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(colorfun_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME colorfun_${suffix} COMMAND colorfun_${suffix})

   # --- the frequency of the inside modes that repeat -----------------------
   # At one the six it reaches unchanged to the bit; away from one the same as
   # z scaled by it, where they read z alone; and the other modes never moved.
   xaos_add_test_binary(incolor_frequency_${suffix} ${prec}
                        incolor_frequency_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(incolor_frequency_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME incolor_frequency_${suffix}
            COMMAND incolor_frequency_${suffix})

   # --- the settings of the decompositions ---------------------------------
   # Where they start, what there was, to the bit; away from it, what each
   # setting says, and the rings of the inside through k*f.
   xaos_add_test_binary(decomposition_${suffix} ${prec}
                        decomposition_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(decomposition_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME decomposition_${suffix} COMMAND decomposition_${suffix})

   # --- the sizing of the outside's fbm marks, and the tessellation -------
   # Fixed, what there was, to the bit; a factor of nought is fixed; the
   # doublings exact; nothing but the outside's fbm modes moves; and a tile
   # for every point of every tiling.
   xaos_add_test_binary(fbm_scaling_${suffix} ${prec}
                        fbm_scaling_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(fbm_scaling_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME fbm_scaling_${suffix} COMMAND fbm_scaling_${suffix})

   # --- how the tessellation colours its tiles ------------------------------
   # Where it starts, what there was, to the bit; where a point stands in its
   # tile; the decomposition settings reach the angles and nothing else; a
   # flat tile is the same whatever it is coloured by; the frequency scales
   # the tiles exactly.
   xaos_add_test_binary(tessellation_${suffix} ${prec}
                        tessellation_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(tessellation_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME tessellation_${suffix} COMMAND tessellation_${suffix})

   # --- the layers, the orbit traps and the transparency palette ------------
   # One opaque layer is the picture the old loops draw, to the bit, for every
   # formula under every colouring; a layer's own calculation is its own; what
   # is laid over what; what a trap catches, against the orbit by hand and
   # against trap() of a user formula; and the pictures traps are made of.
   xaos_add_test_binary(layers_${suffix} ${prec}
                        layers_test.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/layers.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/juliaview.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/fractal.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/plane.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/trapimage.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/timers.cpp
                        ${CMAKE_SOURCE_DIR}/src/util/xerror.cpp
                        ${SFFE_SOURCES})
   target_include_directories(layers_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)
   add_test(NAME layers_${suffix} COMMAND layers_${suffix})

   # --- the iteration loops ------------------------------------------------
   # The formula table exposes every loop as an iterationfunc, so they can be
   # driven directly over a grid without going through the renderer; the
   # checksums cover the arithmetic and the colouring that follows it.
   xaos_add_test_binary(engine_ref_${suffix} ${prec}
                        engine_ref.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/formulas.cpp
                        ${CMAKE_SOURCE_DIR}/src/engine/phist.cpp
                        ${SFFE_SOURCES})
   target_include_directories(engine_ref_${suffix}
                              PRIVATE ${CMAKE_SOURCE_DIR}/src/engine)

   # Checksums are only meaningful against a reference recorded at the same
   # precision: the formulas that branch on a sign (Barnsley 1-3, Symmetric)
   # legitimately land on the other branch when the mantissa grows, so a
   # long double reference "fails" a correct quad build. Each precision that
   # has a recorded file gets compared; one that does not is still built and
   # run, which is enough to catch a crash.
   #
   # long double is itself more than one precision: the recorded file is for
   # the 64-bit mantissa of x87, and on Apple Silicon (53 bits) or Linux on ARM
   # (113) a long double build looks for one named after its own width.
   set(engine_record ${suffix})
   if(prec STREQUAL "USE_LONG_DOUBLE" AND NOT XAOS_LDBL_BITS STREQUAL "64")
      set(engine_record ${suffix}.ldbl${XAOS_LDBL_BITS})
   endif()
   set(engine_expected
       ${CMAKE_CURRENT_SOURCE_DIR}/engine_ref.${engine_record}.expected)
   if(EXISTS ${engine_expected})
      add_test(NAME engine_unchanged_${suffix}
               COMMAND ${CMAKE_COMMAND}
                       "-DEXE=${XAOS_TEST_RUN}$<TARGET_FILE:engine_ref_${suffix}>"
                       -DEXPECTED=${engine_expected}
                       -P ${CMAKE_CURRENT_SOURCE_DIR}/compare_engine.cmake)
   else()
      add_test(NAME engine_runs_${suffix} COMMAND engine_ref_${suffix})
      message(STATUS
         "tests: no recorded checksums for ${prec}; engine_ref_${suffix} is "
         "run but not compared. Record them with:\n"
         "    engine_ref_${suffix} > tests/engine_ref.${engine_record}.expected")
   endif()
endforeach()

# Saving a position and loading it back has to land on the same image. This
# drives the built binary rather than compiling anything, so it lives outside
# the per-precision loop and runs once, against whichever XaoS was built. It
# goes through tests/positions and the fork's own examples in examples/MS-XaoS.
#
# It earns its keep: the palette used to be written after the filters, and a
# position combining a palette with the palette emulation filter came back in
# different colours -- one of the 169 shipped examples was affected, and
# nothing would have reported it.
if(TARGET XaoS)
   add_test(NAME position_roundtrip
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DPOSITIONS=${CMAKE_CURRENT_SOURCE_DIR}/positions
                    -DEXAMPLES=${CMAKE_SOURCE_DIR}/examples/MS-XaoS
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/roundtrip
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/roundtrip.cmake)
   # -render opens no window, but Qt still wants a display to start on Linux,
   # and a build machine or a CI runner has none.
   if(UNIX AND NOT APPLE)
      set_tests_properties(position_roundtrip PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()

   # Adaptive antialiasing through the binary: a render with -adaptiveaa has
   # to come out the same with one thread and with several, differ from the
   # plain 2x2 it starts from, and a sample count it does not take has to be
   # refused rather than quietly replaced.
   add_test(NAME adaptive_render
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DPOSITION=${CMAKE_CURRENT_SOURCE_DIR}/positions/frequency.xpf
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/adaptive
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/adaptive_render.cmake)
   if(UNIX AND NOT APPLE)
      set_tests_properties(adaptive_render PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()

   # The picture of an orbit trap through the binary: saved beside the
   # position, moved with it, missing, out of its directory, and saved in it.
   # The last is a preference, which only a system with files for those lets a
   # test set without touching the user's.
   if(UNIX AND NOT APPLE)
      set(embed 1)
   else()
      set(embed 0)
   endif()
   add_test(NAME trap_images
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DIMAGE=${CMAKE_SOURCE_DIR}/xdg/default.png
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/trap_images
                    -DEMBED=${embed}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/trap_images.cmake)
   if(UNIX AND NOT APPLE)
      set_tests_properties(trap_images PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()

   # An SVG as that picture: how large it is drawn, -svgscale, what it may not
   # bring in; and no Julia window in a render.
   add_test(NAME trap_drawing
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DIMAGE=${CMAKE_SOURCE_DIR}/xdg/default.png
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/trap_drawing
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/trap_drawing.cmake)
   if(UNIX AND NOT APPLE)
      set_tests_properties(trap_drawing PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()

   # The layer whose palette another one moves, kept the same through adding,
   # deleting and moving layers, and what is saved of it and of the light.
   add_test(NAME layer_shift
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/layer_shift
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/layer_shift.cmake)
   if(UNIX AND NOT APPLE)
      set_tests_properties(layer_shift PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()

   # What a position of an older version leaves unsaid or says by a number
   # that has since become another mode's.
   add_test(NAME old_positions
            COMMAND ${CMAKE_COMMAND}
                    "-DXAOS=${XAOS_TEST_RUN}$<TARGET_FILE:XaoS>"
                    -DWORK=${CMAKE_CURRENT_BINARY_DIR}/old_positions
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/old_positions.cmake)
   if(UNIX AND NOT APPLE)
      set_tests_properties(old_positions PROPERTIES
                           ENVIRONMENT QT_QPA_PLATFORM=offscreen)
   endif()
endif()
