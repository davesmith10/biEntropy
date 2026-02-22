CXX = g++
CXXFLAGS = -O2 -std=c++17 -Wall -Wextra
TARGET = bientropy

$(TARGET): bientropy.cpp
	$(CXX) $(CXXFLAGS) -o $(TARGET) bientropy.cpp -lm

clean:
	rm -f $(TARGET)

.PHONY: clean
