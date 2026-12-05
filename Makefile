# make: build everything, make test: run the tests
CXX      ?= c++
CXXFLAGS  = -std=c++17 -O2 -Wall -Wextra -Iinclude
HEADERS   = $(wildcard include/*.h)
PROGS     = paper_bench test_ett test_connectivity test_sssp test_loader test_rr demo_example

all: $(PROGS)

paper_bench: bench/paper_bench.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@
test_%: tests/test_%.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@
demo_example: examples/demo.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $< -o $@

test: test_ett test_connectivity test_sssp test_loader test_rr
	./test_ett && ./test_connectivity && ./test_sssp && ./test_loader && ./test_rr

demo: demo_example
	./demo_example

clean:
	rm -f $(PROGS)

.PHONY: all test demo clean
