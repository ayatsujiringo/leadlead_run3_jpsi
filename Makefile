# Run in src/ or use make -C src from the analysis directory.
CXXFLAGS ?= -O2
CXXFLAGS += -Wall -Wextra -Wpedantic -fPIC -std=c++17 $(shell root-config --cflags)
ROOTLIBS := $(shell root-config --glibs)
ROOT := root -l -b -q
BUILD := .build
export CCACHE_DIR ?= $(CURDIR)/$(BUILD)/ccache
export CCACHE_TEMPDIR ?= $(CURDIR)/$(BUILD)
export XDG_CACHE_HOME ?= $(CURDIR)/$(BUILD)/cache

SOURCES := SignalExtraction SignalFit LegacySignalExtraction HistogramManager \
           CalculateEfficiency ComputeYields SystematicUncertainty CombineSystematics SystematicsQA
OBJECTS := $(addprefix $(BUILD)/,$(addsuffix .o,$(SOURCES)))
LIB := $(BUILD)/SignalExtraction.so

.PHONY: all clean run current matched signal efficiency yields systematics
all: $(LIB)

$(BUILD):
	mkdir -p $@

vpath %.cpp signal efficiency systematics
$(BUILD)/%.o: %.cpp | $(BUILD)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(LIB): $(OBJECTS)
	$(CXX) $(LDFLAGS) -shared -o $@ $^ $(ROOTLIBS)

-include $(OBJECTS:.o=.d)

signal: signal-current signal-matched
efficiency: efficiency-current efficiency-matched
yields: yields-current yields-matched
run: current matched
systematics: systematics-current systematics-matched

STUDIES := masswindow fitrange residualbkg DCA TPCkaisquare TPCncls PID
CURRENT_SCANS := $(addprefix scan-current-,$(STUDIES))
MATCHED_SCANS := $(addprefix scan-matched-,$(STUDIES))

.PHONY: signal-current signal-matched efficiency-current efficiency-matched yields-current yields-matched
.PHONY: $(CURRENT_SCANS) $(MATCHED_SCANS) scans-current scans-matched combine-current combine-matched
.PHONY: systematics-current systematics-matched

signal-current signal-matched: $(LIB)
	$(ROOT) 'runYield.C($(if $(filter signal-matched,$@),true,false),"signal")'

efficiency-current efficiency-matched: $(LIB)
	$(ROOT) 'runYield.C($(if $(filter efficiency-matched,$@),true,false),"efficiency")'

yields-current yields-matched: $(LIB)
	$(ROOT) 'runYield.C($(if $(filter yields-matched,$@),true,false))'

$(CURRENT_SCANS): scan-current-%: $(LIB)
	$(ROOT) 'runSystematics.C(false,"$*")'

$(MATCHED_SCANS): scan-matched-%: $(LIB)
	$(ROOT) 'runSystematics.C(true,"$*")'

scans-current: $(CURRENT_SCANS)
scans-matched: $(MATCHED_SCANS)

# Full analysis. Combine only after the nominal yields and all scans are ready.
current: yields-current scans-current
	$(MAKE) combine-current
matched: yields-matched scans-matched
	$(MAKE) combine-matched

# Independent systematic studies use the existing nominal yields.root.
systematics-current: scans-current
	$(MAKE) combine-current
systematics-matched: scans-matched
	$(MAKE) combine-matched

combine-current combine-matched: $(LIB)
	$(ROOT) 'runSystematics.C($(if $(filter combine-matched,$@),true,false),"combine")'

clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) $(LIB)
