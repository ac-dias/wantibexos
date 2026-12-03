include makefile.inc

IS_IFX := $(findstring ifx, $(FOR))

SRC_DIR   := ./src
BUILD_DIR := ./build
BIN_DIR   := $(DIR)
UTILS_DIR := ./utils

ifeq ($(IS_IFX), ifx)
    MOD_OUT_FLAG := -module $(BUILD_DIR)
else
    MOD_OUT_FLAG := -J$(BUILD_DIR)
endif


FC_FLAGS := $(OMP) $(COND) $(EXTRA) -I$(BUILD_DIR)
L_FLAGS  := $(OMP) $(LIBS) $(COND) $(EXTRA) -I$(BUILD_DIR)

SUBROUTINE_NAMES := \
    berry_curvature_subs \
    boltzmann_subs \
    bse_hamiltonian_io \
    bse_realbasis \
    bse_symmetry \
    bse_formfactor \
    bse_fastkernel \
    bse_subs \
    bse_subs_kpath \
    bse_q_optics \
    bse_eph_subs \
    bse_subs_temp \
    special_funct \
    ei_spec_funct \
    dielectric_models \
    coulomb_pot \
    diel-pp-subs \
    dos_subs \
    efmass-subs \
    general_subs \
    hamiltonians \
    hamiltonian_tb \
    mhkpack_subs \
    module_input_read \
    optics \
    spin_txt_subs \
    emission_subs \
    coulomb_pot_gw \
    gw_subs \
    bcast_input_read 

SUBPROGRAM_NAMES := \
    bands-kpath-tool \
    berry_curvature_bz-tool \
    berry_curvature_kpath-tool \
    bse_diel-tool \
    bse_diel-tool-pol \
    bse_kpath-tool \
    bse_kpath-tool-temp \
    bse_solver-tool-diel \
    bse_solver-tool-diel-temp \
    diel-pp-bse \
    diel-pp-bse-pol \
    tdos-tool-stxt \
    diel-pp \
    diel-pp-pol \
    efmass \
    exciton_lifetime \
    sp_diel-tool \
    sp_diel-tool-pol \
    sp_opt_bz-tool \
    sp_solver-tool-diel \
    boltzmann_transport \
    emission_PL \
    s_gw_mesh 

SUBROUTINE_OBJS := $(foreach name,$(SUBROUTINE_NAMES),$(BUILD_DIR)/subroutines/$(name).o)
SUBPROGRAM_OBJS := $(foreach name,$(SUBPROGRAM_NAMES),$(BUILD_DIR)/subprograms/$(name).o)
MODULE_OBJECTS  := $(SUBROUTINE_OBJS) $(SUBPROGRAM_OBJS)
INPUT_MODULE_OBJ := $(BUILD_DIR)/subroutines/module_input_read.o 
$(filter-out $(INPUT_MODULE_OBJ),$(MODULE_OBJECTS)): $(INPUT_MODULE_OBJ)

$(BUILD_DIR)/subprograms/bse_solver-tool-diel.o: $(BUILD_DIR)/subroutines/bse_q_optics.o $(BUILD_DIR)/subroutines/bse_eph_subs.o
$(BUILD_DIR)/subprograms/bse_solver-tool-diel-temp.o: $(BUILD_DIR)/subroutines/bse_eph_subs.o
$(BUILD_DIR)/subroutines/bse_subs.o: $(BUILD_DIR)/subroutines/bse_q_optics.o
$(BUILD_DIR)/subroutines/bse_subs.o $(BUILD_DIR)/subprograms/bse_solver-tool-diel.o: $(BUILD_DIR)/subroutines/bse_fastkernel.o
$(BUILD_DIR)/subprograms/bse_solver-tool-diel.o: $(BUILD_DIR)/subroutines/bse_realbasis.o
$(BUILD_DIR)/subroutines/bse_subs.o $(BUILD_DIR)/subroutines/bse_subs_temp.o $(BUILD_DIR)/subroutines/bse_subs_kpath.o \
    $(BUILD_DIR)/subprograms/bse_solver-tool-diel.o $(BUILD_DIR)/subprograms/bse_solver-tool-diel-temp.o \
    $(BUILD_DIR)/subprograms/bse_kpath-tool.o $(BUILD_DIR)/subprograms/bse_kpath-tool-temp.o: \
    $(BUILD_DIR)/subroutines/bse_formfactor.o
$(BUILD_DIR)/subroutines/coulomb_pot.o: $(BUILD_DIR)/subroutines/dielectric_models.o

MAIN_SRC  := $(SRC_DIR)/wtb_main.F90
MAIN_EXEC := $(BIN_DIR)/wtb.x
LIB_FILE  := $(BUILD_DIR)/libwtb.a

PCE_SOURCES    := $(UTILS_DIR)/slme/pce-code.f90 $(UTILS_DIR)/slme/pce-subs.f90
HUCKEL_SOURCES := $(UTILS_DIR)/huckel2wtb/src/overlaps_jc.f90 $(UTILS_DIR)/huckel2wtb/src/diagonalize.f90 $(UTILS_DIR)/huckel2wtb/src/Huckel_TB.f90
SQ_SOURCES    := $(UTILS_DIR)/slme/sq-curve.f90 $(UTILS_DIR)/slme/pce-subs.f90

all: $(MAIN_EXEC) pp
	@echo "--- Build Complete ---"

main: $(MAIN_EXEC)
	@echo "--- Main Executable Build Complete ---"

test-bse-q-optics: $(BUILD_DIR)/tests/test_bse_q_optics.x
	@$(BUILD_DIR)/tests/test_bse_q_optics.x

$(BUILD_DIR)/tests/test_bse_q_optics.x: tests/test_bse_q_optics.F90 $(BUILD_DIR)/subroutines/bse_q_optics.o makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< $(BUILD_DIR)/subroutines/bse_q_optics.o -o $@ $(L_FLAGS)

test-bse-q0-optics: $(BUILD_DIR)/tests/test_bse_q0_optics.x
	@$(BUILD_DIR)/tests/test_bse_q0_optics.x

$(BUILD_DIR)/tests/test_bse_q0_optics.x: tests/test_bse_q0_optics.F90 $(BUILD_DIR)/subroutines/bse_q_optics.o makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< $(BUILD_DIR)/subroutines/bse_q_optics.o -o $@ $(L_FLAGS)

# Link the real optics, generalized eigensolver and postprocessor routines.
test-nonorth-optics: $(BUILD_DIR)/tests/test_nonorth_optics.x
	@$(BUILD_DIR)/tests/test_nonorth_optics.x

test-v2dlavg: $(BUILD_DIR)/tests/test_v2dlavg.x
	@$(BUILD_DIR)/tests/test_v2dlavg.x

$(BUILD_DIR)/tests/test_v2dlavg.x: tests/test_v2dlavg.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

test-bse-qfold: $(BUILD_DIR)/tests/test_bse_qfold.x
	@$(BUILD_DIR)/tests/test_bse_qfold.x

$(BUILD_DIR)/tests/test_bse_qfold.x: tests/test_bse_qfold.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

test-bse-ff-kq: $(BUILD_DIR)/tests/test_bse_ff_kq.x
	@cd $(BUILD_DIR)/tests && ./test_bse_ff_kq.x

$(BUILD_DIR)/tests/test_bse_ff_kq.x: tests/test_bse_ff_kq.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

test-bse-ff-exlay: $(BUILD_DIR)/tests/test_bse_ff_exlay.x
	@cd $(BUILD_DIR)/tests && ./test_bse_ff_exlay.x

$(BUILD_DIR)/tests/test_bse_ff_exlay.x: tests/test_bse_ff_exlay.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

test-ipa-kblocks: $(BUILD_DIR)/tests/test_ipa_kblocks.x
	@$(BUILD_DIR)/tests/test_ipa_kblocks.x

$(BUILD_DIR)/tests/test_ipa_kblocks.x: tests/test_ipa_kblocks.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

test-excwf: $(BUILD_DIR)/tests/test_excwf_format.x
	@$(BUILD_DIR)/tests/test_excwf_format.x

$(BUILD_DIR)/tests/test_excwf_format.x: tests/test_excwf_format.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

$(BUILD_DIR)/tests/test_nonorth_optics.x: tests/test_nonorth_optics.F90 $(LIB_FILE) makefile.inc
	@mkdir -p $(dir $@)
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

$(MAIN_EXEC): $(LIB_FILE) $(MAIN_SRC) makefile.inc
	@mkdir -p $(BIN_DIR)
	@echo "--- Linking Main Executable: $@ ---"
	$(FOR) $(MAIN_SRC) -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)
	@cp $@ ./build/wtb.x

$(LIB_FILE): $(MODULE_OBJECTS)
	@echo "--- Creating Static Library: $@ ---"
	ar rcs $@ $(MODULE_OBJECTS)

$(BUILD_DIR)/subroutines/%.o: $(SRC_DIR)/subroutines/%.F90 makefile.inc
	@mkdir -p $(dir $@)
	@echo "Compiling Subroutine: $< -> $@"
	$(FOR) -c $< -o $@ $(FC_FLAGS) $(MOD_OUT_FLAG)

$(BUILD_DIR)/subprograms/%.o: $(SRC_DIR)/subprograms/%.F90 makefile.inc
	@mkdir -p $(dir $@)
	@echo "Compiling Subprogram: $< -> $@"
	$(FOR) -c $< -o $@ $(FC_FLAGS) $(MOD_OUT_FLAG)

UTILS_EXECS := $(BIN_DIR)/nc_nv_finder.x \
               $(BIN_DIR)/wtb_symmetry.x \
               $(BIN_DIR)/param_gen.x \
               $(BIN_DIR)/param_gen_vasp.x \
               $(BIN_DIR)/absorbance.x \
               $(BIN_DIR)/pce.x \
               $(BIN_DIR)/huckel2wtb.x \
               $(BIN_DIR)/sq_curve.x \
               
pp: $(UTILS_EXECS)
	@echo "--- Copying Python Scripts ---"
	@cp $(UTILS_DIR)/*.py $(BIN_DIR)

$(BIN_DIR)/nc_nv_finder.x: $(UTILS_DIR)/nc_nv_finder.F90 makefile.inc
	$(FOR) $< -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)

$(BIN_DIR)/wtb_symmetry.x: $(UTILS_DIR)/wtb_symmetry.F90 $(LIB_FILE) makefile.inc
	$(FOR) $< -o $@ -L$(BUILD_DIR) -lwtb $(L_FLAGS)

$(BIN_DIR)/param_gen.x: $(UTILS_DIR)/param_gen.F90 makefile.inc
	$(FOR) $< -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)

$(BIN_DIR)/param_gen_vasp.x: $(UTILS_DIR)/param_gen_vasp.F90 makefile.inc
	$(FOR) $< -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)

$(BIN_DIR)/absorbance.x: $(UTILS_DIR)/absorbance.F90 makefile.inc
	$(FOR) $< -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)

$(BIN_DIR)/pce.x: $(PCE_SOURCES) makefile.inc
	$(FOR) $(PCE_SOURCES) -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)
	
$(BIN_DIR)/sq_curve.x: $(PCE_SOURCES) makefile.inc
	$(FOR) $(SQ_SOURCES) -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)	

$(BIN_DIR)/huckel2wtb.x: $(HUCKEL_SOURCES) makefile.inc
	$(FOR) $(HUCKEL_SOURCES) -o $@ $(L_FLAGS) $(MOD_OUT_FLAG)

clean:
	@echo "--- Cleaning build, bin, and .mod files ---"
	@rm -rf $(BUILD_DIR) 
	@rm -rf $(BIN_DIR)/*.py
	@rm -rf $(BIN_DIR)/*.x
	@rm -f ./*.mod
	@mkdir -p $(BUILD_DIR) 

#$(BUILD_DIR)/subroutines/coulomb_pot.o: $(BUILD_DIR)/subroutines/ei_spec_funct.o

.PHONY: all pp clean main test-bse-q-optics test-bse-q0-optics test-nonorth-optics test-v2dlavg test-bse-ff-kq test-bse-ff-exlay
