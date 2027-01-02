# Adaptive antialiasing through the binary.
#
# Run as: cmake -DXAOS=<binary> -DPOSITION=<plain .xpf> -DWORK=<dir>
#         -P adaptive_render.cmake
#
# POSITION is a position without filters. The test checks that
#  - a render with -adaptiveaa comes out the same with one thread and with
#    three: rows are handed out to whichever thread is free, so the order the
#    pixels are computed in changes from run to run, and the picture must not;
#  - it differs from the antialiasing filter's own, or nothing was done;
#  - a sample count it does not take, a 256-colour image and a position with
#    a filter in the way are refused with an error, not rendered some other
#    way: a render that asked for adaptive antialiasing and got something
#    else would look right and not be.

file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK})
get_filename_component(here ${CMAKE_CURRENT_LIST_FILE} DIRECTORY)

set(failures "")

# Renders POSITION (or another file) as WORK/<prefix>000000.png and leaves
# the exit code in render_rc.
macro(xaos_render prefix input)
   execute_process(COMMAND ${XAOS} -render ${input} -size 120x90
                           -basename ${WORK}/${prefix} ${ARGN}
                   OUTPUT_QUIET ERROR_QUIET RESULT_VARIABLE render_rc)
endmacro()

macro(expect_ok prefix)
   if(NOT render_rc STREQUAL "0")
      list(APPEND failures "${prefix}: exited with ${render_rc}")
   elseif(NOT EXISTS ${WORK}/${prefix}000000.png)
      list(APPEND failures "${prefix}: no image written")
   endif()
endmacro()

macro(expect_refused prefix what)
   if(render_rc STREQUAL "0")
      list(APPEND failures "${what} was not refused")
   endif()
   if(EXISTS ${WORK}/${prefix}000000.png)
      list(APPEND failures "${what} wrote an image anyway")
   endif()
endmacro()

xaos_render(one ${POSITION} -antialiasing -adaptiveaa 16 -threads 1)
expect_ok(one)
xaos_render(three ${POSITION} -antialiasing -adaptiveaa 16 -threads 3)
expect_ok(three)
xaos_render(filter ${POSITION} -antialiasing)
expect_ok(filter)

if(EXISTS ${WORK}/one000000.png AND EXISTS ${WORK}/three000000.png)
   file(SHA256 ${WORK}/one000000.png one)
   file(SHA256 ${WORK}/three000000.png three)
   if(NOT one STREQUAL three)
      list(APPEND failures "one thread and three give different pictures")
   endif()
   if(EXISTS ${WORK}/filter000000.png)
      file(SHA256 ${WORK}/filter000000.png filter)
      if(one STREQUAL filter)
         list(APPEND failures "adaptive antialiasing changed nothing")
      endif()
   endif()
endif()

xaos_render(count ${POSITION} -adaptiveaa 17)
expect_refused(count "a sample count of 17")
xaos_render(c256 ${POSITION} -renderimage 256 -adaptiveaa 16)
expect_refused(c256 "a 256-colour image")
xaos_render(cells ${here}/positions/palette_filter.xpf -adaptiveaa 16)
expect_refused(cells "a position with the palette filter")

if(failures)
   string(REPLACE ";" "\n  " failures "${failures}")
   message(FATAL_ERROR "adaptive antialiasing:\n  ${failures}")
endif()
message(STATUS "adaptive antialiasing: same with 1 and 3 threads, refusals ok")
