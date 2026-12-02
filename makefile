# dis.ex. Run ./configure --cfg=FILE first (writes makefile.inc), then make (make -j is safe).
include makefile.inc

EXEC = dis.ex
OBJ  = obj
VPATH = src src/coeff

GIT_VERSION := $(shell git describe --abbrev=12 --dirty --always --tags 2>/dev/null)
ifeq ($(shell uname -s),Darwin)
  CXXRUNTIME = -lc++
else
  CXXRUNTIME = -lstdc++
endif
CPPFLAGS = -cpp -DGIT_VERSION=\"$(GIT_VERSION)\"
INC  =
LIBS = -L$(LHAPDF)/lib -lLHAPDF -Wl,-rpath,$(LHAPDF)/lib $(CXXRUNTIME)

# framework, coefficient functions (src/coeff), integrand and main program
NAMES = kinds parser params vegas \
        mod_polylogs_real mod_polylog_diff mod_sqrtmast_classical mod_tg1_series mod_tq1_series mod_xgpl_classical mod_xgpl_series mod_hpl mod_zgpl mod_gpls mod_nsq_threshold \
        mod_cis_lo_1 mod_cis_nlo_1 mod_cis_nnlo_0 mod_cis_nnlo_1 \
        mod_3mexp mod_cis_nnlo_2 mod_cis_nnlo_3 mod_cis_bluemlein mod_coeff_fcts \
        integrand main
OBJS = $(patsubst %,$(OBJ)/%.o,$(NAMES))

$(EXEC): $(OBJS)
	$(FC) $(FFLAGS) $(OBJS) $(LIBS) -o $@

$(OBJ)/%.o: %.f90 | $(OBJ)
	$(FC) $(FFLAGS) $(CPPFLAGS) $(INC) -J $(OBJ) -c $< -o $@

$(OBJ):
	mkdir -p $(OBJ)

# module dependencies
$(OBJ)/parser.o: $(OBJ)/kinds.o
$(OBJ)/params.o: $(OBJ)/kinds.o $(OBJ)/parser.o
$(OBJ)/vegas.o: $(OBJ)/params.o
$(OBJ)/mod_polylogs_real.o: $(OBJ)/kinds.o
$(OBJ)/mod_sqrtmast_classical.o $(OBJ)/mod_tg1_series.o $(OBJ)/mod_tq1_series.o: $(OBJ)/mod_polylogs_real.o
$(OBJ)/mod_zgpl.o: $(OBJ)/kinds.o
$(OBJ)/mod_gpls.o: $(OBJ)/mod_zgpl.o $(OBJ)/mod_hpl.o $(OBJ)/params.o $(OBJ)/mod_sqrtmast_classical.o $(OBJ)/mod_tg1_series.o $(OBJ)/mod_tq1_series.o $(OBJ)/mod_xgpl_classical.o $(OBJ)/mod_xgpl_series.o
$(OBJ)/mod_polylog_diff.o: $(OBJ)/mod_polylogs_real.o
$(OBJ)/mod_xgpl_classical.o $(OBJ)/mod_hpl.o: $(OBJ)/mod_polylog_diff.o
$(OBJ)/mod_xgpl_series.o: $(OBJ)/kinds.o
$(OBJ)/mod_cis_lo_1.o $(OBJ)/mod_cis_nlo_1.o $(OBJ)/mod_cis_nnlo_2.o: $(OBJ)/params.o
$(OBJ)/mod_nsq_threshold.o $(OBJ)/mod_cis_nnlo_0.o: $(OBJ)/mod_gpls.o
# evaluated once per z: -O1 compiles in seconds instead of minutes, with the same results
$(OBJ)/mod_nsq_threshold.o: FFLAGS += -O1
$(OBJ)/mod_cis_nnlo_1.o: $(OBJ)/mod_gpls.o $(OBJ)/mod_nsq_threshold.o
$(OBJ)/mod_3mexp.o: $(OBJ)/params.o $(OBJ)/mod_polylogs_real.o
$(OBJ)/mod_cis_bluemlein.o: $(OBJ)/params.o $(OBJ)/mod_hpl.o
$(OBJ)/mod_cis_nnlo_3.o: $(OBJ)/mod_3mexp.o
$(OBJ)/mod_coeff_fcts.o: $(OBJ)/mod_gpls.o $(OBJ)/mod_cis_lo_1.o \
  $(OBJ)/mod_cis_nlo_1.o $(OBJ)/mod_cis_nnlo_0.o $(OBJ)/mod_cis_nnlo_1.o $(OBJ)/mod_cis_nnlo_2.o \
  $(OBJ)/mod_cis_nnlo_3.o $(OBJ)/mod_cis_bluemlein.o
$(OBJ)/integrand.o: $(OBJ)/mod_coeff_fcts.o
$(OBJ)/main.o: $(OBJ)/integrand.o $(OBJ)/vegas.o

.PHONY: clean test
clean:
	rm -rf $(OBJ) $(EXEC)

test: $(EXEC)
	tests/run_tests.sh -j 4
