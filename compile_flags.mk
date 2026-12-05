# What environment are we working in?
SYSTEM ?= $(shell uname -s)
MACHINE ?= $(shell uname -m)

# Set compiler,linker
CXX ?= g++
LD = ${CXX}

# We pass these to the preprocessor
CXX_PURE := $(shell echo ${CXX} | sed -e 's/^ccache //')
CXX_VERSION := $(shell basename ${CXX_PURE})

# Preprocessor flags
CPPFLAGS = -I ${GTTL}/src -DLARGEFILE_SOURCE -D_LARGEFILE64_SOURCE -D_FILE_OFFSET_BITS=64 -DCXXOPTS_NO_REGEX -DCXX_VERSION=\"${CXX_VERSION}\"

# Compiler flags
MARCH ?= native
CFLAGS = -Wall -Werror -Wextra -pedantic -Wno-ignored-attributes -Wunused-parameter -Wpointer-arith -funroll-loops -g -m64 -march=${MARCH}
CXXFLAGS = -std=c++20

# Linker flags
LDFLAGS = -g -m64

# Show compilation time
ifeq ($(filter g++%,$(CXX)), $(CXX))
  ifneq ($(SYSTEM),Darwin)
    ifneq ($(OS),Windows_NT)
      TIME_OPTION=-time
    endif
  endif
endif

# Windows specific fixes, include ZLlib and disable some CRT-warnings from Microsoft
ifeq ($(OS),Windows_NT)
	CPPFLAGS += -D_CRT_SECURE_NO_WARNINGS -D_CRT_NONSTDC_NO_WARNINGS
	VCPKG_ROOT ?= $(VCPKG_INSTALLATION_ROOT)
	ifeq ($(VCPKG_ROOT),)
	  VCPKG_ROOT = C:/vcpkg
	endif
	VCPKG_ROOT_NORM = $(subst \,/,$(VCPKG_ROOT))
	CPPFLAGS += -I $(VCPKG_ROOT_NORM)/installed/x64-windows/include
	# the name of the zlib library changed with updates of the vcpkg port
	# of zlib (zlib.lib, z.lib, and libz.lib since zlib 1.4), so use the
	# first of these names which exists. The conditional is indented by
	# spaces, as make takes a tab-indented $(error ...) for a recipe line.
	VCPKG_LIB_DIR = $(VCPKG_ROOT_NORM)/installed/x64-windows/lib
	ZLIB_LIB_NAMES = z.lib zlib.lib libz.lib
	ZLIB_LIB = $(firstword $(wildcard $(addprefix $(VCPKG_LIB_DIR)/,\
	                                              $(ZLIB_LIB_NAMES))))
  ifeq ($(ZLIB_LIB),)
    ifneq ($(without_zlib),yes)
      $(error none of $(ZLIB_LIB_NAMES) in $(VCPKG_LIB_DIR), which \
              contains: $(notdir $(wildcard $(VCPKG_LIB_DIR)/*.lib)))
    endif
  endif
	LDLIBS += $(ZLIB_LIB)
else
  ifeq ($(SYSTEM),Darwin)
    LDLIBS+=-lm -lz -lpthread
  else
    LDLIBS+=-lm -lz -lpthread -lstdc++
  endif
  SHELL=/bin/bash
endif

# Call-graph profiling
ifeq ($(prof),yes)
  CFLAGS += -pg
  LDFLAGS += -pg
endif

# Conditionally enable valgrind
ifeq ($(valgrind),yes)
  VALGRIND=${GTTL}/scripts/valgrind.sh
endif

# Undefined-behavior sanitizer
ifeq ($(ubsan),yes)
  CFLAGS += -fsanitize=undefined -fno-omit-frame-pointer
  LDFLAGS += -fsanitize=undefined -fno-omit-frame-pointer
  debug := yes
endif

# Thread sanitizer
ifeq ($(tsan),yes)
  CFLAGS += -fsanitize=thread -fno-omit-frame-pointer
  LDFLAGS += -fsanitize=thread -fno-omit-frame-pointer
  debug := yes
endif

# Memory sanitizer
ifeq ($(msan),yes)
  CFLAGS += -fsanitize=memory -fno-omit-frame-pointer
  LDFLAGS += -fsanitize=memory -fno-omit-frame-pointer
  debug := yes
endif

# Address sanitizer
ifeq ($(asan),yes)
  CFLAGS += -fsanitize=address -fno-omit-frame-pointer
  LDFLAGS += -fsanitize=address -fno-omit-frame-pointer
  debug := yes
endif

# We usually want this enabled. So we explicitly have to set debug=yes to disable it.
ifneq ($(debug),yes)
  CXXFLAGS += -O3
  CPPFLAGS += -DNDEBUG
  ifneq ($(SYSTEM),Darwin)
	 ifneq ($(OS),Windows_NT)
      LDLIBS+=-ldl
	 endif
  endif
else
  CXXFLAGS += -Og
endif

# Do not treat linking against outdated ABI-incompatible objects as an error.
ifeq (,$(findstring g++,$(CXX)))
  CFLAGS += -Wno-error=psabi
endif

# Compile without ZLib?
ifeq ($(without_zlib),yes)
  CPPFLAGS += -DGTTL_WITHOUT_ZLIB
endif

# This includes all auto-generated dependency files. .d files are generated in default_targets.mk
-include ${wildcard *.d}

.DEFAULT_GOAL := all
