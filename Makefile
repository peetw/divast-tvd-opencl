# Project name
PROJECT = divast-tvd-gpu

# Main directories
DIR_BIN = bin
DIR_OBJ = obj
DIR_OUT = out
DIR_SRC = src

# Directories to create if not already existant
MKDIR := $(DIR_BIN) $(DIR_OBJ) $(DIR_OUT)

# Binary file
BIN := $(DIR_BIN)/$(PROJECT)

# C++ source files
SRC_CPP := $(wildcard $(DIR_SRC)/*.cpp)
OBJ_CPP := $(patsubst %.cpp,%.o,$(subst $(DIR_SRC),$(DIR_OBJ),$(SRC_CPP)))

# Dependency file
DEP = .depend

# Compiler options
CXXFLAGS = -c -std=c++0x -O3 -march=native -mtune=native -Wall -Werror -Wno-comment
INCLUDES = -I/opt/AMDAPP/include -I/usr/local/cuda/include

# Linker options
LDFLAGS =
LDPATHS = -L/opt/AMDAPP/lib/x86_64 #-L/usr/local/cuda/lib64
LDLIBS = -lconfig++ -lOpenCL

# Non-file targets
.PHONY: all debug clean

# Default target
all: $(MKDIR) $(BIN)

# Debug target
debug: CXXFLAGS := -g $(filter-out -O%, $(CXXFLAGS))
debug: all

# Create directories
$(MKDIR):
	mkdir -p $@

# Create binary
$(BIN): $(OBJ_CPP)
	@$(RM) $(BIN)
	$(CXX) $(LDFLAGS) $^ $(LDPATHS) $(LDLIBS) -o $@
	@echo "\n**** Compiled on: "`date`" ****"

# Determine dependices
$(DEP): $(SRC_CPP)
	@$(CXX) -xc++ $(CXXFLAGS) -MM $^ >> $(DEP)
	@sed -i 's|.*:|$(DIR_OBJ)/&|' $(DEP)

-include $(DEP)

# Compile C++
$(DIR_OBJ)/%.o: $(DIR_SRC)/%.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) $< -o $@

# Clean project
clean:
	$(RM) $(BIN)
	$(RM) $(DEP)
	$(RM) $(OBJ_CPP)
