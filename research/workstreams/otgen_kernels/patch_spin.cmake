# otgen_patch(src dst anchor replacement [header]): copy src to dst with the
# hook header (default otgen_hook.h) prepended and `anchor` replaced. Fails unless the anchor occurs exactly once,
# so a change in the SPIN sources cannot silently drop a hook.
function(otgen_patch src dst anchor replacement)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${src})
  file(READ ${src} text)
  string(FIND "${text}" "${anchor}" first)
  string(FIND "${text}" "${anchor}" last REVERSE)
  if(first EQUAL -1 OR NOT first EQUAL last)
    message(FATAL_ERROR "otgen_patch: anchor must occur exactly once in ${src}: ${anchor}")
  endif()
  string(REPLACE "${anchor}" "${replacement}" text "${text}")
  set(header otgen_hook.h)
  if(ARGC GREATER 4)
    set(header ${ARGV4})
  endif()
  file(WRITE ${dst}.tmp "#include \"${header}\"\n${text}")
  configure_file(${dst}.tmp ${dst} COPYONLY)
endfunction()
