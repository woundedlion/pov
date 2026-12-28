cmake_minimum_required(VERSION 3.29)
include("${CMAKE_CURRENT_LIST_DIR}/header_sections.cmake")

# Audit concrete animation declarations against LARGEST_CONCRETE_ANIM_SIZE.
#
# Animations are CRTP: `class X : public Base<X>`, rooted at AnimationBase.
# Each declaration is classified by the base's template argument:
#   * argument == the class name          -> concrete animation; must be packed.
#   * argument == the class name + '<...>' -> templated animation; its size
#                                             depends on the instantiation, so
#                                             the pack cannot name it.
#   * anything else (e.g. `Derived`)       -> intermediate CRTP base; its own
#                                             subclasses are animations too.
# -D args: CORE_DIR (path to core/), ANIM_HEADER (path to animation.h);
# or FIXTURE_DIR alone for the self-test.


if(DEFINED FIXTURE_DIR)
  file(MAKE_DIRECTORY "${FIXTURE_DIR}")
  foreach(_declaration IN ITEMS
      "class Missing final : public AnimationBase<Missing> {}"
      "class Missing : public AnimationBase<Missing>, public Other<int> {}"
      "class Missing final : public AnimationBase<Missing>, public Other<int> {}"
      "class Missing : public AnimationBase<Animation::Missing> {}"
      "template <typename Derived, int N> class Root : public AnimationBase<Derived> {}\; class Missing : public Root<::Animation::Missing, 3> {}"
      "struct Missing : AnimationBase<Missing> {}"
      "class Missing : public Mixin<int>, public AnimationBase<Missing> {}"
      "template <typename Derived, int N> class Root : public AnimationBase<Derived> {}\; class Missing : public Root<Missing, 3> {}"
      "template <typename P> class Loop : public AnimationBase<Loop<P>> {}\; using Missing = Loop<int>"
      "template <typename P> class Loop : public AnimationBase<Loop<P>> {}\;\n#include <limits>\nusing Missing = Loop<int>"
      "template <typename P> class Loop : public AnimationBase<Loop<P>> {}\; using Missing = Animation::Loop<int>"
      "template <typename P> class Loop : public AnimationBase<Loop<P>> {}\; using Missing = ::Animation::Loop<int>"
      "class Missing : public Present {}"
      "template <typename P> class Loop : public AnimationBase<Loop<P>> {}\; class Missing : public Loop<int> {}"
      "template <typename P> class Child : public Animation::Present {}\; using Missing = Child<int>"
      "class Missing : public Mixin<Other<int>, Present>, private ::Animation::Present {}\; class Unrelated : public Other::Present, public Mixin<Present> {}")
    file(WRITE "${FIXTURE_DIR}/fixture.h"
      "class Present : public AnimationBase<Present> {};\n${_declaration};\nLARGEST_CONCRETE_ANIM_SIZE = largest_sizeof<Present>();\n")
    execute_process(COMMAND "${CMAKE_COMMAND}" "-DCORE_DIR=${FIXTURE_DIR}"
      "-DANIM_HEADER=${FIXTURE_DIR}/fixture.h" -P "${CMAKE_CURRENT_LIST_FILE}"
      RESULT_VARIABLE _rc ERROR_VARIABLE _error)
    if(_rc EQUAL 0 OR NOT _error MATCHES "concrete animation type missing.*Missing")
      message(FATAL_ERROR "missing animation accepted or wrong diagnostic for `${_declaration}`: ${_error}")
    endif()
    file(WRITE "${FIXTURE_DIR}/fixture.h"
      "class Present : public AnimationBase<Present> {};\n${_declaration};\nLARGEST_CONCRETE_ANIM_SIZE = largest_sizeof<Present, Missing>();\n")
    execute_process(COMMAND "${CMAKE_COMMAND}" "-DCORE_DIR=${FIXTURE_DIR}"
      "-DANIM_HEADER=${FIXTURE_DIR}/fixture.h" -P "${CMAKE_CURRENT_LIST_FILE}"
      RESULT_VARIABLE _rc ERROR_VARIABLE _error)
    if(NOT _rc EQUAL 0)
      message(FATAL_ERROR "packed animation rejected for `${_declaration}`: ${_error}")
    endif()
  endforeach()
  file(WRITE "${FIXTURE_DIR}/fixture.h"
    "class Present : public AnimationBase<Present> {};\nLARGEST_CONCRETE_ANIM_SIZE = largest_sizeof<Present, Ghost>();\n")
  execute_process(COMMAND "${CMAKE_COMMAND}" "-DCORE_DIR=${FIXTURE_DIR}"
    "-DANIM_HEADER=${FIXTURE_DIR}/fixture.h" -P "${CMAKE_CURRENT_LIST_FILE}"
    RESULT_VARIABLE _rc ERROR_VARIABLE _error)
  if(_rc EQUAL 0 OR NOT _error MATCHES "names a type that is not a concrete[^:]*: Ghost")
    message(FATAL_ERROR "stale pack entry accepted or wrong diagnostic: ${_error}")
  endif()
  return()
endif()

set(_roots "AnimationBase")
set(_concrete "")
set(_templated "")

file(GLOB_RECURSE _headers "${CORE_DIR}/*.h")
set(_decls "")
set(_decl_name "^>?[ \t\r\n]*(class|struct)[ \t\r\n]+([A-Za-z0-9_]+).*")
set(_aliases "")
foreach(_hdr IN LISTS _headers)
  file(READ "${_hdr}" _text)
  hs_strip_cxx_noise(_text)
  string(REGEX REPLACE "#[ \t]*include[ \t]*<[^\n>]*>" "" _text "${_text}")
  string(REGEX MATCHALL
    "(>[ \t\r\n]*)?(class|struct)[ \t\r\n]+[A-Za-z0-9_]+([ \t\r\n]+final)?[ \t\r\n]*:[^;{]*"
    _matches "${_text}")
  list(APPEND _decls ${_matches})
  string(REGEX MATCHALL
    ">?[ \t\r\n]*using[ \t\r\n]+[A-Za-z0-9_]+[ \t\r\n]*=[ \t\r\n]*((::)?Animation::)?[A-Za-z0-9_]+[ \t\r\n]*<"
    _matches "${_text}")
  list(APPEND _aliases ${_matches})
endforeach()

if(NOT _decls)
  message(FATAL_ERROR
    "no CRTP class declarations found under ${CORE_DIR}; this check cannot "
    "verify the animation pack and must not report success.")
endif()

# Fixpoint: an intermediate base discovered on one pass admits its own
# subclasses on the next.
set(_changed TRUE)
while(_changed)
  set(_changed FALSE)
  foreach(_decl IN LISTS _decls)
    string(REGEX REPLACE "${_decl_name}" "\\2" _name "${_decl}")
    string(REGEX MATCHALL "[A-Za-z0-9_]+[ \t\r\n]*<[^<>]*(<[^<>]*>)?[^<>]*>"
      _bases "${_decl}")
    foreach(_base_decl IN LISTS _bases)
      string(REGEX REPLACE "^([A-Za-z0-9_]+).*" "\\1" _base "${_base_decl}")
      if(NOT _base IN_LIST _roots)
        continue()
      endif()
      string(REGEX REPLACE "^[^<]*<(.*)>$" "\\1" _arg "${_base_decl}")
      string(STRIP "${_arg}" _arg)
      string(REGEX REPLACE "^(::)?Animation::[ \t\r\n]*" "" _arg "${_arg}")
      string(REGEX REPLACE "^([A-Za-z0-9_]+([ \t\r\n]*<[^<>]*>)?)[ \t\r\n]*,.*$"
        "\\1" _arg "${_arg}")
      if(_arg STREQUAL "${_name}")
        if(NOT _name IN_LIST _concrete)
          list(APPEND _concrete "${_name}")
        endif()
      elseif(_arg MATCHES "^${_name}[ \t\r\n]*<")
        if(NOT _name IN_LIST _templated)
          list(APPEND _templated "${_name}")
        endif()
      elseif(NOT _name IN_LIST _roots)
        list(APPEND _roots "${_name}")
        set(_changed TRUE)
      endif()
    endforeach()
  endforeach()
endwhile()

# Concrete specializations and their subclasses can depend on each other.
set(_changed TRUE)
while(_changed)
  set(_changed FALSE)
  foreach(_alias IN LISTS _aliases)
    if(_alias MATCHES "^>")
      continue()
    endif()
    string(REGEX REPLACE
      "^[ \t\r\n]*using[ \t\r\n]+([A-Za-z0-9_]+)[ \t\r\n]*=[ \t\r\n]*((::)?Animation::)?([A-Za-z0-9_]+).*$"
      "\\1;\\4" _pair "${_alias}")
    list(GET _pair 0 _name)
    list(GET _pair 1 _target)
    if(_target IN_LIST _templated AND NOT _name IN_LIST _concrete)
      list(APPEND _concrete "${_name}")
      set(_changed TRUE)
    endif()
  endforeach()

  foreach(_decl IN LISTS _decls)
    string(REGEX REPLACE "${_decl_name}" "\\2" _name "${_decl}")
    if(_name IN_LIST _concrete OR _name IN_LIST _templated)
      continue()
    endif()
    string(REGEX REPLACE "^[^:]*:(.*)$" "\\1" _bases "${_decl}")
    while(_bases MATCHES "<[^<>]*>")
      string(REGEX REPLACE "<[^<>]*>" "" _bases "${_bases}")
    endwhile()
    string(REPLACE "," ";" _bases "${_bases}")
    foreach(_base IN LISTS _bases)
      if(NOT _base MATCHES "^[ \t\r\n]*((private|protected|public|virtual)[ \t\r\n]+)*((::)?Animation::)?([A-Za-z0-9_]+)[ \t\r\n]*$")
        continue()
      endif()
      set(_base "${CMAKE_MATCH_5}")
      if(_base IN_LIST _concrete OR _base IN_LIST _templated)
        if(_decl MATCHES "^>")
          list(APPEND _templated "${_name}")
        else()
          list(APPEND _concrete "${_name}")
        endif()
        set(_changed TRUE)
        break()
      endif()
    endforeach()
  endforeach()
endwhile()

# The pack: the argument list of largest_sizeof<...>() feeding
# LARGEST_CONCRETE_ANIM_SIZE.
file(READ "${ANIM_HEADER}" _anim)
hs_strip_cxx_noise(_anim KEEP_STRINGS)
if(NOT _anim MATCHES "LARGEST_CONCRETE_ANIM_SIZE[ \t\r\n]*=[ \t\r\n]*largest_sizeof<([^>]*)>")
  message(FATAL_ERROR
    "cannot find `LARGEST_CONCRETE_ANIM_SIZE = largest_sizeof<...>` in "
    "${ANIM_HEADER}; the inline-storage audit this check pins is gone or was "
    "renamed.")
endif()
string(REPLACE "Animation::" "" _pack_text "${CMAKE_MATCH_1}")
string(REGEX MATCHALL "[A-Za-z0-9_]+" _packed "${_pack_text}")

set(_missing "")
foreach(_name IN LISTS _concrete)
  if(NOT _name IN_LIST _packed)
    list(APPEND _missing "${_name}")
  endif()
endforeach()

set(_stale "")
foreach(_name IN LISTS _packed)
  if(NOT _name IN_LIST _concrete)
    list(APPEND _stale "${_name}")
  endif()
endforeach()

if(_missing)
  string(REPLACE ";" ", " _missing_list "${_missing}")
  message(FATAL_ERROR
    "concrete animation type missing from LARGEST_CONCRETE_ANIM_SIZE: "
    "${_missing_list}. Every non-templated AnimationBase subclass must be named "
    "in the pack in ${ANIM_HEADER}, or its size is never checked against the "
    "TimelineEvent inline-storage budget in a build that does not add() it.")
endif()

if(_stale)
  string(REPLACE ";" ", " _stale_list "${_stale}")
  message(FATAL_ERROR
    "LARGEST_CONCRETE_ANIM_SIZE names a type that is not a concrete "
    "AnimationBase subclass: ${_stale_list}. Remove it from the pack in "
    "${ANIM_HEADER}, or the audit measures a type the timeline never stores.")
endif()

list(LENGTH _concrete _nconcrete)
list(LENGTH _templated _ntemplated)
message(STATUS
  "animation pack: all ${_nconcrete} concrete AnimationBase subclasses are "
  "named in LARGEST_CONCRETE_ANIM_SIZE (${_ntemplated} templated ones are "
  "sized per instantiation and excluded)")
