CC      ?= clang
CFLAGS  ?= -O3 -Wall -Wextra
BUILD   := build

M4_CC    ?= clang
M4_FLAGS ?= --target=thumbv7em-none-eabi -mcpu=cortex-m4 -mthumb -ffreestanding \
            -O3 -Wall -Wextra -fstack-usage -DPQM4 -DSNOVA_M4 -DSNOVA_M4_ASM \
            -Itest/m4_stubs/freestanding -Itest/m4_stubs/pqm4

ALL_SCHEMES := \
	snova-I-S snova-I-S-aes snova-I-B snova-I-B-aes snova-I-K snova-I-K-aes \
	snova-III-S snova-III-S-aes snova-III-B snova-III-B-aes snova-III-K snova-III-K-aes \
	snova-V-S snova-V-S-aes snova-V-B snova-V-B-aes snova-V-K snova-V-K-aes

SCHEMES ?= $(ALL_SCHEMES)
HOST_SRCS := test/rng.c test/aes.c

.PHONY: all sync kat kat-fast m4-check clean

all: kat m4-check

sync:
	python3 scripts/sync_schemes.py

$(BUILD):
	mkdir -p $(BUILD)

kat: $(BUILD)
	@for s in $(SCHEMES); do \
		dir=crypto_sign/$$s/m4f; \
		$(CC) $(CFLAGS) -I$$dir -Itest -o $(BUILD)/kat_$$s \
			test/PQCgenKAT_sign.c $(HOST_SRCS) \
			$$dir/sign.c $$dir/snova_m4_bs.c $$dir/symmetric_m4.c || exit 1; \
		(cd $(BUILD) && ./kat_$$s) || exit 1; \
	done
	python3 test/verify_kat.py $(BUILD)

kat-fast:
	$(MAKE) kat SCHEMES="snova-I-K snova-I-K-aes"

m4-check: $(BUILD)
	@for s in $(SCHEMES); do \
		dir=crypto_sign/$$s/m4f; \
		out=$(BUILD)/m4_$$s; \
		mkdir -p $$out; \
		for f in sign.c snova_m4_bs.c symmetric_m4.c; do \
			$(M4_CC) $(M4_FLAGS) -I$$dir -c $$dir/$$f -o $$out/$${f%.c}.o || exit 1; \
		done; \
		$(M4_CC) --target=thumbv7em-none-eabi -mcpu=cortex-m4 -mthumb -c $$dir/gf16_m4_mac.S -o $$out/gf16_m4_mac.o || exit 1; \
		echo "=== $$s (Cortex-M4 static stack) ==="; \
		grep -E "genkeys|sign|verify" $$out/snova_m4_bs.su; \
	done

clean:
	rm -rf $(BUILD)
