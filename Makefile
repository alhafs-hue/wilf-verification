# Verification programs for
#   M. F. Marashdeh, "An upper bound for the type of a numerical semigroup,
#   and a reduction of Wilf's conjecture"

CC     ?= cc
CFLAGS ?= -O3 -Wall

all: verify conjcheck

# Assertions (V1)-(V11) of Section 8, over all numerical semigroups of genus <= 31.
# Runtime about 4 minutes.  Set MAXG lower for a quick check, e.g. MAXG=22.
MAXG ?= 31
V3G  ?= 22

verify: verify.c
	$(CC) $(CFLAGS) -DMAXG=$(MAXG) -DV3G=$(V3G) -o $@ $<

# Conjectures 4.9 and 5.2 alone, pushed to genus 35.  Runtime about 90 seconds.
CONJG ?= 35

conjcheck: conjcheck.c
	$(CC) $(CFLAGS) -DMAXG=$(CONJG) -o $@ $<

check: all
	./verify
	./conjcheck

clean:
	rm -f verify conjcheck

.PHONY: all check clean
