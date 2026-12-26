# A drawing (an SVG) as the picture of an orbit trap: how large it is drawn,
# what a render makes of that, and that it brings in no file of its own accord.
# And that a render has nothing of the window with the Julia set in it.
#
# Run as: cmake -DXAOS=<binary> -DIMAGE=<picture> -DWORK=<dir>
#         -P trap_drawing.cmake

file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK})
set(ENV{XDG_CONFIG_HOME} ${WORK}/config)

set(shapes "<path d=\"M50 3 61 38 98 38 68 60 79 97 50 74 21 97 32 60 2 38 39 38Z\" fill=\"#e02040\"/>")
function(drawing name inside)
   file(WRITE ${WORK}/${name}.svg
        "<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" viewBox=\"0 0 100 100\">${shapes}${inside}</svg>")
endfunction()
function(position name picture more)
   file(WRITE ${WORK}/${name}.xpf "(initstate)
(maxiter 60)
(outcoloring 25)
(orbittrap 'point 0 0 1.5 10 'closest 0 1 'distance)
(trapimage \"${picture}.svg\")
${more}(view -0.6 0 3 3)
")
endfunction()

# Leaves the checksum of the render in ${out}.
function(render name out)
   execute_process(COMMAND ${XAOS} -render ${name}.xpf -size 120x90
                           -basename ${out} ${ARGN}
                   WORKING_DIRECTORY ${WORK} OUTPUT_VARIABLE said
                   ERROR_VARIABLE said RESULT_VARIABLE rc)
   if(NOT rc STREQUAL "0")
      message(FATAL_ERROR "rendering ${name} ${ARGN} exited with ${rc}: ${said}")
   endif()
   file(MD5 ${WORK}/${out}000000.png sum)
   set(${out} ${sum} PARENT_SCOPE)
endfunction()
function(same one other what)
   if(NOT ${one} STREQUAL ${other})
      message(FATAL_ERROR "${what}")
   endif()
endfunction()
function(different one other what)
   if(${one} STREQUAL ${other})
      message(FATAL_ERROR "${what}")
   endif()
endfunction()

drawing(star "")
position(plain star "")
position(start star "(trapresolution 2048)\n")
position(small star "(trapresolution 40)\n")
position(large star "(trapresolution 400)\n")
position(huge star "(trapresolution 1000000)\n")
render(plain plain)
render(start start)
render(small small)
render(large large)
same(plain start "a drawing does not start at 2048 pixels")
different(small large "the resolution asked for changes nothing")

# The scale of a render is that of the resolution, whatever that is; outside
# what there can be the nearest is used; and pictures without drawings do not
# mind.
render(small scaled -svgscale 10)
same(scaled large "40 pixels ten times over are not 400")
render(plain least -svgscale 0.0001)
position(sixteen star "(trapresolution 16)\n")
render(sixteen sixteen)
same(least sixteen "the least a drawing has is not sixteen pixels")
foreach(wrong 0 -2 5000 nan much)
   execute_process(COMMAND ${XAOS} -render plain.xpf -size 40x30
                           -basename wrong -svgscale ${wrong}
                   WORKING_DIRECTORY ${WORK} OUTPUT_VARIABLE said
                   ERROR_VARIABLE said RESULT_VARIABLE rc)
   if(rc STREQUAL "0")
      message(FATAL_ERROR "-svgscale ${wrong} went by in silence")
   endif()
endforeach()

# Only what is in the file: a position from someone else must not show, or
# touch, a file it was never given. The same picture inside it is seen.
configure_file(${IMAGE} ${WORK}/linked.png COPYONLY)
set(at "x=\"0\" y=\"0\" width=\"100\" height=\"100\"")
foreach(link "linked.png" "${WORK}/linked.png" "file://${WORK}/linked.png")
   drawing(linking "<image ${at} xlink:href=\"${link}\"/>")
   position(linking linking "")
   render(linking linking)
   same(linking plain "a drawing brought in ${link}")
endforeach()
set(dot "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNkYPj/HwADBwIAMCbHYQAAAABJRU5ErkJggg==")
drawing(holding "<image ${at} xlink:href=\"data:image/png;base64,${dot}\"/>")
position(holding holding "")
render(holding holding)
different(holding plain "a picture inside the drawing is not seen")

# saved, it comes back as large as it was
file(READ ${WORK}/small.xpf text)
file(WRITE ${WORK}/saving.xpf "${text}(savepos \"saved.xpf\")\n")
render(saving saving)
file(READ ${WORK}/saved.xpf text)
if(NOT text MATCHES "\\(trapresolution 40\\)")
   message(FATAL_ERROR "the resolution is not saved: ${text}")
endif()
render(saved saved)
same(saved small "saved, the drawing is another size")

# The window with the Julia set is no part of a render, nor of a position.
file(READ ${WORK}/plain.xpf text)
file(WRITE ${WORK}/julia.xpf "${text}(fastjulia #t)\n")
render(julia julia)
same(julia plain "fast Julia mode shows in a render")
file(WRITE ${WORK}/saving.xpf "${text}(fastjulia #t)\n(savepos \"saved.xpf\")\n")
render(saving saving)
file(READ ${WORK}/saved.xpf text)
if(text MATCHES "fastjulia")
   message(FATAL_ERROR "fast Julia mode is in a position: ${text}")
endif()

message(STATUS "a drawing is as large as asked for, and is only itself")
