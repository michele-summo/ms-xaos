# Which layer a palette shift moves, when the layers around it change.
#
# Run as: cmake -DXAOS=<binary> -DWORK=<dir> -P layer_shift.cmake
#
# A layer names the one whose palette it moves by its number, so whatever
# numbers the layers again has to number that again with them: a layer put in
# below it, one taken away, one moved past it. What is saved after says whether
# it did. And a position that asks for none of this saves none of it, so that
# it still opens where these commands are not known.

file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK})
set(ENV{XDG_CONFIG_HOME} ${WORK}/config)

# Runs the commands after a stack of four, the second moving the third and the
# fourth the first, and wants the shifts saved to be those given.
function(expect name commands)
   file(WRITE ${WORK}/${name}.xaf "(initstate)
(maxiter 20)
(layeradd \"B\" 'shared)
(layeradd \"C\" 'shared)
(layeradd \"D\" 'shared)
(layerset 2 \"B\" #t 100 'shift-palette-up)
(layerset 4 \"D\" #t 100 'shift-palette-down)
(layershift 2 3 0.5)
(layershift 4 1 2)
${commands}
(savepos \"${name}.xpf\")
")
   execute_process(COMMAND ${XAOS} -render ${name}.xaf -size 40x30
                           -basename ${name}
                   WORKING_DIRECTORY ${WORK} OUTPUT_VARIABLE said
                   ERROR_VARIABLE said RESULT_VARIABLE rc)
   if(NOT rc STREQUAL "0")
      message(FATAL_ERROR "${name} exited with ${rc}: ${said}")
   endif()
   file(READ ${WORK}/${name}.xpf saved)
   string(REGEX MATCHALL "\\(layer(shift|light) [^)]*\\)" found "${saved}")
   if(NOT "${found}" STREQUAL "${ARGN}")
      message(FATAL_ERROR "${name}: saved ${found} and not ${ARGN}")
   endif()
endfunction()

expect(as_told "" "(layershift 2 3 0.5)" "(layershift 4 1 2)")
expect(added "(layerselect 1)\n(layeradd \"new\" 'shared)"
       "(layershift 3 4 0.5)" "(layershift 5 1 2)")
expect(first_deleted "(layerdelete 1)"
       "(layershift 1 2 0.5)" "(layershift 3 0 2)")
expect(moved_down "(layermove 3 1)"
       "(layershift 3 1 0.5)" "(layershift 4 2 2)")
expect(moved_up "(layermove 1 4)"
       "(layershift 1 2 0.5)" "(layershift 3 4 2)")
# one that is not there cannot be named, and to name itself is the one below
expect(refused "(layershift 2 9 4)\n(layershift 4 4 2)"
       "(layershift 2 3 0.5)" "(layershift 4 0 2)")
expect(started_again "(layershift 2 0 1)\n(layershift 4 0 1)")
expect(light "(layershift 2 0 1)\n(layershift 4 0 1)
(layerlight #t 99 0 -3 #f)" "(layerlight #t 16 1 0 #f)")
expect(light_off "(layershift 2 0 1)\n(layershift 4 0 1)
(layerlight #t -2 50 3 #t)\n(layerlight #f 0 100 1 #f)")
