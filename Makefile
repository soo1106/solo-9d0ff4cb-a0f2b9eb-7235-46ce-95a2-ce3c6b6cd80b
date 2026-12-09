# cable_solver 构建文件（普通构建 + ASan 自测构建）
CXX      ?= g++
CXXSTD   ?= c++17
WARN     ?= -Wall -Wextra -Wpedantic
OPT      ?= -O2
CXXFLAGS ?= -std=$(CXXSTD) $(OPT) $(WARN)

BIN      := cable_solver
ASAN_BIN := cable_solver_asan
SRC      := cpp/cable.cpp

.PHONY: all clean asan selftest asan-selftest

all: $(BIN)

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $<

# AddressSanitizer + UndefinedBehaviorSanitizer 自测构建（不做优化也可，-O1 便于栈回溯）
asan: $(ASAN_BIN)

$(ASAN_BIN): $(SRC)
	$(CXX) -std=$(CXXSTD) -O1 -g $(WARN) \
		-fsanitize=address,undefined -fno-omit-frame-pointer \
		-o $@ $<

selftest: $(BIN)
	./$(BIN) selftest

asan-selftest: $(ASAN_BIN)
	ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 ./$(ASAN_BIN) selftest

clean:
	rm -f $(BIN) $(ASAN_BIN)
