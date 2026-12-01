include deps/common.mk

# McLuffy's tests take seconds, so other runners would join the run only after it ends, and fail.
export TEST_RUNNERS ?= 1
