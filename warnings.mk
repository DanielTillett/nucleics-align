# Shared by the library, tools, tests and standalone examples.
WARNINGS = -Wall -Wextra -Wpedantic -Wshadow -Wconversion
ifeq ($(WERROR),1)
WARNINGS += -Werror
endif
override CFLAGS += $(WARNINGS) -Werror=implicit-function-declaration -std=c11
override CXXFLAGS += $(WARNINGS) -std=c++11

# These defines apply only to the C++ examples.
STL_HARDENING ?= auto
STL_MODE := $(STL_HARDENING)
ifeq ($(STL_MODE),auto)
STL_MODE := $(if $(DEBUG),extensive,fast)
endif
ifneq ($(STL_MODE),off)
ifeq ($(filter fast extensive,$(STL_MODE)),)
$(error STL_HARDENING must be auto, fast, extensive or off)
endif
ifeq ($(shell uname -s),Darwin)
override CXXFLAGS += -D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_$(if $(filter extensive,$(STL_MODE)),EXTENSIVE,FAST)
else
override CXXFLAGS += -D_GLIBCXX_ASSERTIONS=1
endif
endif
