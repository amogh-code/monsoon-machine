CC      = clang
CFLAGS  = -std=gnu11 -O3 -march=native -ffast-math -fno-finite-math-only -Wall -Wno-psabi -Wno-invalid-feature-combination
SRC     = src/spectral.c src/dynamics.c src/surface.c src/physics.c
BUILD  ?= build

$(BUILD)/season: CFLAGS += -DTUNE
$(BUILD)/%: tools/%.c $(SRC) src/engine.h
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< $(SRC) -lm

$(BUILD)/test_spectral: test/test_spectral.c src/spectral.c src/engine.h
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) -o $@ $< src/spectral.c -lm

# The browser build: wasi-libc supplies the maths functions, nothing else.
WASM_FLAGS = --target=wasm32-wasi -mexec-model=reactor -std=gnu11 -O3 -msimd128 -ffast-math \
             -fno-finite-math-only -Wall -Wno-psabi -Wl,--strip-all -Wl,-z,stack-size=1048576
$(BUILD)/monsoon.wasm: src/web.c $(SRC) src/engine.h
	@mkdir -p $(BUILD)
	$(CC) $(WASM_FLAGS) -o $@ src/web.c $(SRC) -lm

test: $(BUILD)/test_spectral
	$(BUILD)/test_spectral
	node test/browser_build.mjs
.PHONY: test
