# make -C test/cofactor:  checks src/Cofactor.cpp against GMP (needs gmpxx)
SRC = ../../src
check: check_cofactor
	./check_cofactor
check_cofactor: check_cofactor.cpp $(SRC)/Cofactor.cpp $(SRC)/Cofactor.h
	$(CXX) -std=c++20 -O2 -Wall -Wextra -I$(SRC) -o $@ check_cofactor.cpp $(SRC)/Cofactor.cpp $(SRC)/Primes.cpp $(SRC)/common.cpp -lgmpxx -lgmp
clean:
	rm -f check_cofactor
.PHONY: check clean
