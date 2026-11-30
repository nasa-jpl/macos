# macos_write_if_changed(<file> <text>...)
#
# file(WRITE) for a file generated at configure time: the pieces of <text> are
# joined as file(WRITE) joins them, and the file is written only if it is
# missing or its content differs.
#
# Why: file(WRITE) gives the file a new date on every configure, and the build
# then recompiles everything that includes it.  On Windows a configure after a
# change to a comment rebuilt giza, macos.exe and mmacos, about four minutes
# (L. Marchen, 2026-11-30).
#
# Each argument is taken whole (ARGV<n>), so a semicolon inside a quoted piece
# is kept, as file(WRITE) keeps it.
function(macos_write_if_changed out_file)
  set(_text "")
  math(EXPR _last "${ARGC} - 1")
  if(_last GREATER 0)
    foreach(_i RANGE 1 ${_last})
      string(APPEND _text "${ARGV${_i}}")
    endforeach()
  endif()

  set(_old "")
  set(_have FALSE)
  if(EXISTS "${out_file}")
    file(READ "${out_file}" _old)
    set(_have TRUE)
  endif()
  if(NOT _have OR NOT _old STREQUAL _text)
    file(WRITE "${out_file}" "${_text}")
  endif()
endfunction()
