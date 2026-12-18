VERITIG_VERSION := "1.2.0"
VERITIG_UPDATE := "December 18, 2026"
VERITIG_DEBUG := 0
BUILD_DATE := "$(shell date)"

CXX=g++
CXXFLAGS = -O2 -Wall -std=c++17 -DVERITIG_VERSION=\"$(VERITIG_VERSION)\" -DBUILD_DATE=\"$(BUILD_DATE)\" -DVERITIG_UPDATE=\"$(VERITIG_UPDATE)\" -DVERITIG_DEBUG=$(VERITIG_DEBUG)
TARGET_EXEC := veritig
BUILD_DIR := ./build
SRC_DIRS := ./src

SRCS := $(shell find $(SRC_DIRS) -name '*.cpp')
OBJS := $(SRCS:%=$(BUILD_DIR)/%.o)
DEPS := $(OBJS:.o=.d)

# -MMD -MP: rebuild an object when a header it includes changes.
$(BUILD_DIR)/$(TARGET_EXEC): $(OBJS)
	$(CXX) $(OBJS) -o $@

$(BUILD_DIR)/%.cpp.o: %.cpp
	mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

clean:
	rm -rf $(BUILD_DIR)

-include $(DEPS)

.PHONY: clean
