# Where the picture of an orbit trap goes when a position is saved, and what
# comes back of it.
#
# Run as: cmake -DXAOS=<binary> -DIMAGE=<picture> -DWORK=<dir>
#         -DEMBED=<0|1, whether a preference can be set> -P trap_images.cmake
#
# Saved the way it is by default, the picture is a copy in a directory beside
# the position, which names it by a relative path: the two moved together are
# still the same image, and the position on its own says what is missing. Saved
# in the position, there is one file and it needs no other.

file(REMOVE_RECURSE ${WORK})
file(MAKE_DIRECTORY ${WORK}/a/pictures)
set(ENV{XDG_CONFIG_HOME} ${WORK}/config)
get_filename_component(suffix ${IMAGE} EXT)
configure_file(${IMAGE} "${WORK}/a/pictures/a trap${suffix}" COPYONLY)

set(position "(initstate)
(maxiter 60)
(outcoloring 25)
(orbittrap 'point 0 0 1.5 10 'closest 0 1 'distance)
(trapimage \"pictures/a trap${suffix}\")
(view -0.6 0 3 3)
")

# Renders file inside dir as name000000.png and leaves how it went in rc and
# what it said in said.
macro(render dir file name)
   execute_process(COMMAND ${XAOS} -render ${file} -size 80x60 -basename ${name}
                   WORKING_DIRECTORY ${dir} OUTPUT_VARIABLE said
                   ERROR_VARIABLE said RESULT_VARIABLE rc)
endmacro()
macro(render_well dir file name)
   render(${dir} ${file} ${name})
   if(NOT rc STREQUAL "0")
      message(FATAL_ERROR "rendering ${dir}/${file} exited with ${rc}: ${said}")
   endif()
   file(MD5 ${dir}/${name}000000.png picture)
endmacro()

file(WRITE ${WORK}/a/in.xpf "${position}")
file(WRITE ${WORK}/a/save.xaf "${position}(savepos \"out.xpf\")\n")
render_well(${WORK}/a in.xpf in)
set(wanted ${picture})

# the trap without its picture is another image, or none of this shows a thing
string(REGEX REPLACE "\\(trapimage [^\n]*\n" "" without "${position}")
file(WRITE ${WORK}/a/without.xpf "${without}")
render_well(${WORK}/a without.xpf without)
if(picture STREQUAL wanted)
   message(FATAL_ERROR "the picture of the trap does not show")
endif()

# A copy beside it: the directory the position is read from, and not the one
# the program is run from, is where it is looked for. Its name is made one
# that any file system takes.
render_well(${WORK}/a save.xaf saving)
file(READ ${WORK}/a/out.xpf saved)
if(NOT saved MATCHES "\\(trapimage \"xaos-images/([0-9a-f]+-a_trap${suffix})\"\\)")
   message(FATAL_ERROR "the position does not name a copy beside it: ${saved}")
endif()
set(copy "${WORK}/a/xaos-images/${CMAKE_MATCH_1}")
file(MD5 ${IMAGE} original)
file(MD5 "${copy}" copied)
if(NOT original STREQUAL copied)
   message(FATAL_ERROR "the copy is not the picture")
endif()
file(MAKE_DIRECTORY ${WORK}/moved)
file(RENAME ${WORK}/a/out.xpf ${WORK}/moved/out.xpf)
file(RENAME ${WORK}/a/xaos-images ${WORK}/moved/xaos-images)
render_well(${WORK} moved/out.xpf moved)
if(NOT picture STREQUAL wanted)
   message(FATAL_ERROR "moved with its picture, the position draws another")
endif()

# saved from there, the copy keeps its name instead of gaining a second hash
file(APPEND ${WORK}/moved/out.xpf "(savepos \"moved/again.xpf\")\n")
render_well(${WORK} moved/out.xpf again)
file(GLOB copies ${WORK}/moved/xaos-images/*)
list(LENGTH copies count)
if(NOT count EQUAL 1)
   message(FATAL_ERROR "saving again made another copy: ${copies}")
endif()

# Without the picture, and with a path that leaves the position's directory,
# where the file is: an error can only be the refusal. What it says is in the
# language of whoever runs this, so the words are not looked at.
file(MAKE_DIRECTORY ${WORK}/alone)
configure_file(${WORK}/moved/again.xpf ${WORK}/alone/out.xpf COPYONLY)
render(${WORK}/alone out.xpf alone)
if(rc STREQUAL "0" OR NOT said MATCHES "Error: ")
   message(FATAL_ERROR "a picture that is not there went by in silence: ${rc} ${said}")
endif()
foreach(path "../a/pictures/a trap${suffix}" "${WORK}/a/pictures/a trap${suffix}")
   string(REPLACE "pictures/a trap${suffix}" "${path}" outside "${position}")
   file(WRITE ${WORK}/alone/outside.xpf "${outside}")
   render(${WORK}/alone outside.xpf outside)
   if(rc STREQUAL "0" OR NOT said MATCHES "Error: ")
      message(FATAL_ERROR "${path} was read: ${rc} ${said}")
   endif()
endforeach()

# In the position, where the preference asks for it.
if(EMBED)
   file(REMOVE_RECURSE ${WORK}/a/xaos-images)
   file(WRITE "${WORK}/config/XaoS Project/XaoS.conf"
        "[MainWindow]\nembedTrapImages=true\n")
   render_well(${WORK}/a save.xaf saving)
   if(EXISTS ${WORK}/a/xaos-images)
      message(FATAL_ERROR "a picture kept in the position was also copied")
   endif()
   file(MAKE_DIRECTORY ${WORK}/embedded)
   file(RENAME ${WORK}/a/out.xpf ${WORK}/embedded/out.xpf)
   render_well(${WORK}/embedded out.xpf embedded)
   if(NOT picture STREQUAL wanted)
      message(FATAL_ERROR "the picture in the position is not the one it had")
   endif()
endif()

message(STATUS "a copy beside the position, or the picture in it: the same image")
