# ── Paths ─────────────────────────────────────────────────────────────────────
# Adjust RAYLIB_SRC to wherever you cloned raylib
RAYLIB_SRC ?= raylib/src

SRC        = ca_raylib.c
TARGET     = ca
WEB_TARGET = ca.html

# ── Native build ───────────────────────────────────────────────────────────────
CC      = gcc
CFLAGS  = -O2 -I$(RAYLIB_SRC)
LDFLAGS = $(RAYLIB_SRC)/libraylib.web.a -lGL -lm -lpthread -ldl -lrt -lX11

$(TARGET): $(SRC)
	$(CC) $(CFLAGS) $(SRC) $(LDFLAGS) -o $(TARGET)

# ── Web build (Emscripten) ────────────────────────────────────────────────────
# Produces ca.html  ca.js  ca.wasm
# Serve with:  python3 -m http.server 8080  then open http://localhost:8080/ca.html
#
# -s ASYNCIFY is NOT needed because we use emscripten_set_main_loop instead.
# ALLOW_MEMORY_GROWTH handles the large hash table (N=1<<20 entries).
EMCC       = emcc
EM_CFLAGS  = -O2 -I$(RAYLIB_SRC) \
             -s USE_GLFW=3 \
             -s ASYNCIFY=0 \
             -s ALLOW_MEMORY_GROWTH=1 \
             -s INITIAL_MEMORY=134217728 \
             --shell-file shell.html \
             -s EXPORTED_RUNTIME_METHODS='["cwrap"]'

# raylib needs to be compiled to WASM too — use the pre-built web library
# if you have it, or point at the Emscripten-compiled libraylib.web.a
RAYLIB_WEB_LIB ?= $(RAYLIB_SRC)/libraylib.web.a

web: $(SRC) shell.html
	$(EMCC) $(EM_CFLAGS) $(SRC) $(RAYLIB_WEB_LIB) -o $(WEB_TARGET)

# ── Convenience ───────────────────────────────────────────────────────────────
run: $(TARGET)
	./$(TARGET)

serve: web
	python3 -m http.server 8080

clean:
	rm -f $(TARGET) ca.html ca.js ca.wasm ca.data

.PHONY: web run serve clean
