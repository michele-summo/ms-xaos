# What a position saved by an older XaoS says without saying it.
#
# Run as: cmake -DXAOS=<binary> -DWORK=<dir> -P old_positions.cmake
#
# Each case is written the old way and the way it is saved today, and the two
# have to draw the same picture; or has to differ from what it is not.

file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK})
set(ENV{XDG_CONFIG_HOME} ${WORK}/config)

function(draw name commands sum)
   file(WRITE ${WORK}/${name}.xpf "(initstate)\n${commands}\n")
   execute_process(COMMAND ${XAOS} -render ${name}.xpf -size 48x36
                           -basename ${name}
                   WORKING_DIRECTORY ${WORK} OUTPUT_VARIABLE said
                   ERROR_VARIABLE said RESULT_VARIABLE rc)
   if(NOT rc STREQUAL "0")
      message(FATAL_ERROR "${name} exited with ${rc}: ${said}")
   endif()
   file(MD5 ${WORK}/${name}000000.png md5)
   set(${sum} ${md5} PARENT_SCOPE)
endfunction()

function(same name old new)
   draw(${name}_old "${old}" a)
   draw(${name}_new "${new}" b)
   if(NOT a STREQUAL b)
      message(FATAL_ERROR "${name}: not the picture it was")
   endif()
endfunction()

function(apart name one other)
   draw(${name}_one "${one}" a)
   draw(${name}_other "${other}" b)
   if(a STREQUAL b)
      message(FATAL_ERROR "${name}: the same picture twice")
   endif()
endfunction()

# True colour was mode 10 on both sides, and said which one after.
set(seen "(maxiter 30)\n(view -0.6 0 3 3)")
same(inside "${seen}\n(incoloring 10)\n(intcoloring 7)"
     "${seen}\n(intcoloring 7)\n(incoloring 22)")
same(outside "${seen}\n(outcoloring 10)\n(outtcoloring 3)"
     "${seen}\n(outtcoloring 3)\n(outcoloring 17)")
same(both "${seen}\n(outcoloring 10)\n(incoloring 10)\n(intcoloring 7)\n(outtcoloring 3)"
     "${seen}\n(outcoloring 17)\n(incoloring 22)\n(intcoloring 7)\n(outtcoloring 3)")
# One side names its true colour where the other leaves it at the first.
same(one_named "${seen}\n(outcoloring 10)\n(incoloring 10)\n(intcoloring 7)"
     "${seen}\n(outcoloring 17)\n(incoloring 22)\n(intcoloring 7)")
# A 10 that names no true colour is the mode that has the number today, and so
# is one saved after the true colour it does not use.
apart(inside_today "${seen}\n(incoloring 10)" "${seen}\n(incoloring 22)")
apart(outside_today "${seen}\n(outcoloring 10)" "${seen}\n(outcoloring 17)")
same(named_first "${seen}\n(intcoloring 7)\n(incoloring 10)"
     "${seen}\n(incoloring 10)")

# ...which is how a position of more layers saves it.
set(stack "${seen}\n(intcoloring 7)\n(outtcoloring 3)\n(incoloring 10)
(outcoloring 10)\n(layeradd \"b\" 'shared)\n(incoloring 1)")
draw(stack "${stack}" a)
draw(stack_saving "${stack}\n(savepos \"saved.xpf\")" unused)
file(READ ${WORK}/saved.xpf saved)
string(REPLACE "(initstate)" "" saved "${saved}")
draw(stack_again "${saved}" b)
if(NOT a STREQUAL b)
   message(FATAL_ERROR "the layers saved are not the ones drawn: ${saved}")
endif()

# A position says nothing of its iterations where there are 170.
set(deep "(outcoloring 1)\n(view -0.7436 0.1318 0.004 0.004)")
same(iterations "${deep}" "${deep}\n(maxiter 170)")
apart(iterations_counted "${deep}" "${deep}\n(maxiter 100)")

# True colour inside is drawn with a smooth mode outside as with any other.
set(inner "(maxiter 30)\n(view -0.1 0 0.3 0.3)\n(intcoloring 7)\n(incoloring 22)")
same(smooth_outside "${inner}" "${inner}\n(outcoloring 9)")
same(smooth_log_outside "${inner}" "${inner}\n(outcoloring 10)")
same(smooth_with_edges "${inner}\n(outedge 1)"
     "${inner}\n(outedge 1)\n(outcoloring 9)")
