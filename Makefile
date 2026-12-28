CXX = c++
CXXFLAGS = -O3 -std=c++17 -Wall -Wextra -Wpedantic -pthread -ffp-contract=off

a.out: main.o matrix.o solver.o parallel.o
	$(CXX) $(CXXFLAGS) main.o matrix.o solver.o parallel.o -o a.out

main.o: main.cpp functions.h
	$(CXX) $(CXXFLAGS) -c main.cpp

matrix.o: matrix.cpp functions.h
	$(CXX) $(CXXFLAGS) -c matrix.cpp

solver.o: solver.cpp functions.h parallel.h
	$(CXX) $(CXXFLAGS) -c solver.cpp

parallel.o: parallel.cpp parallel.h
	$(CXX) $(CXXFLAGS) -c parallel.cpp

.PHONY: clean
clean:
	rm -f main.o matrix.o solver.o parallel.o a.out
