# =============================================================================
# L1 GNSS Engine — Makefile
# =============================================================================
# Usage:
#   make          — build the project (default)
#   make run      — build and run
#   make clean    — remove build artifacts
#   make rebuild  — clean then build
#   make debug    — build with debug symbols (AddressSanitizer enabled)
# =============================================================================

# --- Toolchain ---------------------------------------------------------------
CC      := gcc

# --- Directories -------------------------------------------------------------
SRC_DIR   := src
INC_DIR   := include
BUILD_DIR := build

# --- Target binary -----------------------------------------------------------
TARGET := $(BUILD_DIR)/gnss_engine

# --- Sources & objects -------------------------------------------------------
SRCS := $(wildcard $(SRC_DIR)/*.c)
OBJS := $(patsubst $(SRC_DIR)/%.c, $(BUILD_DIR)/%.o, $(SRCS))

# --- Flags -------------------------------------------------------------------
CFLAGS       := -Wall -Wextra -Wpedantic -std=c11 -I$(INC_DIR)
RELEASE_FLAGS := -O2
DEBUG_FLAGS   := -g3 -O0 -fsanitize=address,undefined
LDFLAGS       :=
LDLIBS        := -lm

# Default build is release
CFLAGS += $(RELEASE_FLAGS)

# --- Default target ----------------------------------------------------------
.PHONY: all
all: $(TARGET)

# --- Link --------------------------------------------------------------------
$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) $(LDFLAGS) $^ -o $@ $(LDLIBS)
	@echo "Built: $@"

# --- Compile -----------------------------------------------------------------
$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

# --- Ensure build dir exists -------------------------------------------------
$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

# --- Run ---------------------------------------------------------------------
.PHONY: run
run: all
	@echo "Running $(TARGET)..."
	@$(TARGET)

# --- Debug build -------------------------------------------------------------
.PHONY: debug
debug: CFLAGS := -Wall -Wextra -Wpedantic -std=c11 -I$(INC_DIR) $(DEBUG_FLAGS)
debug: clean $(TARGET)

# --- Clean -------------------------------------------------------------------
.PHONY: clean
clean:
	rm -f $(BUILD_DIR)/*.o $(TARGET)
	@echo "Cleaned."

# --- Rebuild -----------------------------------------------------------------
.PHONY: rebuild
rebuild: clean all
