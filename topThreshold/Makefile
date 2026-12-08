# Makefile for TopThreshold LHE generators & hard-diffractive validation suite.
#
# Usage:
#   make -j2 PYTHIA8=/path/to/pythia8318
#   make test-diffractive PYTHIA8=/path/to/pythia8318

PYTHIA8 ?= /home/antigravity/pythia8

CXX        := g++
CXX_COMMON := -O2 -std=c++17 -pedantic -W -Wall -Wshadow -fPIC

EXES := main_topThreshold_lhe main_diffractive_topThreshold_lhe test_diffractive_topThreshold

PYTHIA8_CONFIG := $(shell command -v pythia8-config 2> /dev/null)

ifneq ($(wildcard $(PYTHIA8)/include/Pythia8/Pythia.h),)
  PYTHIA8_CXXFLAGS := -I$(PYTHIA8)/include -DPYTHIA8_XMLDIR=\"$(PYTHIA8)/share/Pythia8/xmldoc\"
  PYTHIA8_LIBS     := -L$(PYTHIA8)/lib -Wl,-rpath,$(PYTHIA8)/lib -lpythia8 -ldl
else ifneq ($(PYTHIA8_CONFIG),)
  PYTHIA8_CXXFLAGS := $(shell pythia8-config --cppflags)
  PYTHIA8_LIBS     := $(shell pythia8-config --libs)
else
  PYTHIA8_CXXFLAGS := -I$(PYTHIA8)/include
  PYTHIA8_LIBS     := -L$(PYTHIA8)/lib -Wl,-rpath,$(PYTHIA8)/lib -lpythia8 -ldl
endif

.PHONY: all test-diffractive clean

all: $(EXES)

main_topThreshold_lhe: main_topThreshold_lhe.cc
	$(CXX) $(CXX_COMMON) $(PYTHIA8_CXXFLAGS) $< -o $@ $(PYTHIA8_LIBS)

main_diffractive_topThreshold_lhe: main_diffractive_topThreshold_lhe.cc
	$(CXX) $(CXX_COMMON) $(PYTHIA8_CXXFLAGS) $< -o $@ $(PYTHIA8_LIBS)

test_diffractive_topThreshold: test_diffractive_topThreshold.cc
	$(CXX) $(CXX_COMMON) $(PYTHIA8_CXXFLAGS) $< -o $@ $(PYTHIA8_LIBS)

test-diffractive: test_diffractive_topThreshold
	./test_diffractive_topThreshold

clean:
	rm -f main_diffractive_topThreshold_lhe test_diffractive_topThreshold *.lhe *.mpi