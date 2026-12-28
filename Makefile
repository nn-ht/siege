# Copyright (C) 2026 Nunziante Immediata. GNU GPL version 3 only.
CC ?= cc
CFLAGS ?= -O3
WARN = -std=c99 -pedantic-errors -Wall -Wextra
BUILD = build
CORE = mt search tiny pattern linear period pair triple four beam nested partial partial128 aligned shifted slim direct bridge sieve cross
OBJECTS = $(CORE:%=$(BUILD)/%.o)
COMPILE = $(CC) $(CPPFLAGS) -Isrc $(CFLAGS) $(WARN)

all: siege

siege: $(OBJECTS) $(BUILD)/main.o
	$(CC) $(CFLAGS) $(LDFLAGS) $^ $(LDLIBS) -lm -o $@

$(BUILD):
	mkdir -p $@

$(BUILD)/%.o: src/%.c src/siege.h | $(BUILD)
	$(COMPILE) -c $< -o $@

$(BUILD)/aligned.o: src/rows.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -c $< -o $@

$(BUILD)/shifted.o: src/rows.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -DSHIFTED -c $< -o $@

$(BUILD)/slim.o: src/rows.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -DSLIM -c $< -o $@

$(BUILD)/direct.o: src/rows.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -DDIRECT -c $< -o $@

$(BUILD)/sieve.o: src/rows.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -DSIEVE -c $< -o $@

$(BUILD)/cross.o: src/bridge.c src/siege.h src/join.h | $(BUILD)
	$(COMPILE) -DCROSS -c $< -o $@

$(BUILD)/bridge.o: src/join.h
$(BUILD)/beam.o $(BUILD)/nested.o: src/frontier.h
$(BUILD)/partial.o: src/nested.c src/siege.h src/frontier.h | $(BUILD)
	$(COMPILE) -DPARTIAL=127 -c $< -o $@
$(BUILD)/partial128.o: src/nested.c src/siege.h src/frontier.h | $(BUILD)
	$(COMPILE) -DPARTIAL=128 -c $< -o $@
$(BUILD)/linear.o: src/interval.h

clean:
	rm -rf $(BUILD) siege

.PHONY: all clean

$(BUILD)/test-linear.o: src/linear.c src/siege.h src/interval.h tests/coverage.h | $(BUILD)
	$(COMPILE) -DSIEGE_TEST -c $< -o $@

$(BUILD)/test: tests/test.c $(filter-out $(BUILD)/linear.o,$(OBJECTS)) $(BUILD)/test-linear.o
	$(COMPILE) -DSIEGE_TEST $(LDFLAGS) $^ $(LDLIBS) -lm -o $@

test: siege $(BUILD)/test
	$(BUILD)/test
	@set -e; for src in examples/*.b98; do \
	    seed=$${src%.b98}.seed; ./siege --check "$$seed" "$$src"; \
	    ./siege --decode "$$seed" | cmp - "$$src"; \
	done
	printf '0 0' > $(BUILD)/empty.seed
	./siege </dev/null | cmp - $(BUILD)/empty.seed
	printf '1 186' | ./siege -d | grep -qx '@'
	printf '1 -153' | ./siege -d > $(BUILD)/lf
	printf '\n' | cmp - $(BUILD)/lf
	printf "@" | ./siege --fast | grep -qx "1 186"
	printf '@' | ./siege --exact | ./siege -d | grep -qx '@'
	./siege --fast examples/limitlisp.b98 | ./siege -c - examples/limitlisp.b98
	./siege --method linear examples/limitlisp.b98 | ./siege -c - examples/limitlisp.b98
	! ./siege -c $(BUILD)/empty.seed examples/limitlisp.b98 2>/dev/null
	! printf '1 -' | ./siege -d 2>/dev/null
	! printf '18446744073709551616 0' | ./siege -d 2>/dev/null
	! printf '1 1x' | ./siege -d 2>/dev/null
	! printf '0 0 0' | ./siege -d 2>/dev/null
	! printf '\r\n' | ./siege -o $(BUILD)/empty.seed 2>/dev/null
	printf '0 0' | cmp - $(BUILD)/empty.seed
	! ./siege --seconds nan examples/limitlisp.b98 2>/dev/null
	! ./siege --exact --seconds 0.00001 examples/limitlisp.b98 2>/dev/null
	printf '\000\011\015\177\377~~' > $(BUILD)/raw
	cat examples/limitlisp.seed examples/limitlisp.b98 >> $(BUILD)/raw
	./siege --bundle --method linear $(BUILD)/raw -o $(BUILD)/archive
	./siege --bundle --check $(BUILD)/archive $(BUILD)/raw
	./siege --bundle --decode $(BUILD)/archive | cmp - $(BUILD)/raw
	! ./siege -d $(BUILD)/archive 2>/dev/null
	! printf 'SIEGE1\n1 0' | ./siege --bundle -d 2>/dev/null
	! printf 'SIEGE1\n2293 0\n' | ./siege --bundle -d 2>/dev/null
	printf '  x  \n\n @  \n' > $(BUILD)/spaces
	./siege --method linear $(BUILD)/spaces | ./siege --check - $(BUILD)/spaces

	test "$$(printf '%s' '+&[A-Z]*@;.' | ./siege --pattern)" = '9 458785'
	test "$$(printf '%s' '[A-Z]*q.4' | ./siege --pattern)" = '17 48'
	test "$$(printf '%s' '*' | ./siege --pattern --max-length 1 --max-bytes 3)" = '1 0'
	test "$$(printf '%s' '?' | ./siege --pattern --max-bytes 12 --start 4294967295)" = '1 4294967295'
	! printf '?' | ./siege --max-length 5 2>/dev/null
	test "$$(printf 'zzzz\nq*\n' | ./siege --patterns --max-bytes 3)" = '1 0'
	test "$$(printf '??\n?' | ./siege --patterns --start 4294967295 --max-bytes 12)" = '1 4294967295'
	! printf 'a\n\nb' | ./siege --patterns 2>/dev/null
	! printf '?' | ./siege --pattern --patterns 2>/dev/null
	! printf '?' | ./siege --patterns --method scan 2>/dev/null
	! printf '?' | ./siege --first q 2>/dev/null
	! printf '?' | ./siege --method scan --first q 2>/dev/null
	! printf '?' | ./siege --method nested --first '' 2>/dev/null
	! printf '' | ./siege --method beam --first q 2>/dev/null
	! printf '?' | ./siege --method beam --bundle --first q 2>/dev/null
	test "$$(printf "%s" "{BMau>*Txk~uf'" | ./siege --pattern --max-length 2000 --max-bytes 9)" = '1028 1043'
	! printf "%s" "{BMau>*Txk~uf'" | ./siege --pattern --max-length 1027 --max-bytes 9 2>/dev/null
	! printf '?' | ./siege --pattern --max-length 4294967295 2>/dev/null
	! printf '?' | ./siege --pattern --max-length 0 2>/dev/null
	! printf '?' | ./siege --pattern --fast 2>/dev/null
	! printf '?' | ./siege --pattern --bundle 2>/dev/null
	! printf '@' | ./siege --pattern --max-bytes 4 -o $(BUILD)/empty.seed 2>/dev/null
	printf '0 0' | cmp - $(BUILD)/empty.seed
	! printf '[a-' | ./siege --pattern 2>/dev/null
	! printf '*' | ./siege --pattern --max-bytes 0 2>/dev/null

test-full: test test-nested test-partial
	$(BUILD)/test full


test-golf: siege
	./siege --method span examples/limitlisp.b98 -o $(BUILD)/limitlisp.seed
	cmp examples/limitlisp.seed $(BUILD)/limitlisp.seed

SEED ?= seed
test-runtime: test-golf
	@set -e; run() { \
	    printf '%s' "$$1" > $(BUILD)/stdin; \
	    printf '%s' "$$2" > $(BUILD)/expected; \
	    $(SEED) examples/limitlisp.seed < $(BUILD)/stdin > $(BUILD)/stdout 2> $(BUILD)/stderr; \
	    test ! -s $(BUILD)/stderr || { cat $(BUILD)/stderr; exit 1; }; \
	    cmp $(BUILD)/expected $(BUILD)/stdout; \
	}; \
	p=$$(cat examples/limitlisp.lisp); t='(((()))())())'; \
	run '())' ')'; run "$$t" '(())())'; \
	run "($$p$$t" '(())())'; run "($$p($$p$$t" '(())())'; \
	echo 'LimitLISP runtime tests passed'

.PHONY: test test-full test-golf test-runtime

.PHONY: test-examples
test-examples: test-golf
	@set -e; for s in zero hello hello-888 turn add display; do \
	    stream=0; case "$$s" in \
	        zero) method=scan ;; \
	        hello|turn) method=beam ;; \
	        hello-888) method=beam; stream=1 ;; \
	        add) method=ring; stream=1 ;; \
	        display) method=span ;; \
	    esac; \
	    ./siege -v --seconds 0 --method "$$method" --stream "$$stream" "examples/$$s.b98" -o "$(BUILD)/$$s.seed"; \
	    cmp "$(BUILD)/$$s.seed" "examples/$$s.seed"; \
	done

.PHONY: test-nested
test-nested: siege
	dd if=examples/display.b98 of=$(BUILD)/prefix.b98 bs=1 count=31 2>/dev/null
	./siege --check tests/display-prefix.seed $(BUILD)/prefix.b98
	./siege --method nested --stream 1970 --seconds 0 $(BUILD)/prefix.b98 -o $(BUILD)/prefix.seed
	cmp tests/display-prefix.seed $(BUILD)/prefix.seed
	{ printf '?'; tail -c +2 $(BUILD)/prefix.b98; } >$(BUILD)/variant.b98
	./siege --method nested --stream 1970 --first '&' --seconds 0 $(BUILD)/variant.b98 -o $(BUILD)/variant.seed
	cmp tests/display-prefix.seed $(BUILD)/variant.seed

.PHONY: test-partial
test-partial: siege
	./siege --method partial --stream 979 --seconds 0 tests/partial.b98 -o $(BUILD)/partial.seed
	test "$$(wc -c < $(BUILD)/partial.seed)" -eq 1217
	./siege -c $(BUILD)/partial.seed tests/partial.b98
	./siege --method partial128 --stream 2484 --seconds 0 tests/partial128.b98 -o $(BUILD)/partial128.seed
	test "$$(wc -c < $(BUILD)/partial128.seed)" -eq 1227
	./siege -c $(BUILD)/partial128.seed tests/partial128.b98
