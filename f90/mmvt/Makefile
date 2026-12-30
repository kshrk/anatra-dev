HOME=.
LIB=../lib

EXEF=mmvt.x
TRGT=mmvt

# ==========================================================
# Source codes
# ==========================================================

OBJ=$(LIB)/util.f90      \
    $(LIB)/const.f90     \
    $(LIB)/input.f90     \
    $(LIB)/output.f90    \
    $(LIB)/cv.f90        \
    $(HOME)/ctrl.f90     \
    $(HOME)/analyze.f90  \
    $(HOME)/main.f90

# No external math library is required.
# (MATHLIB / FFTLIB passed from install.sh are ignored.)

chk_ifort := $(shell which ifort    >/dev/null 2>&1 && echo 1 || echo 0)
chk_ifx   := $(shell which ifx      >/dev/null 2>&1 && echo 1 || echo 0)
chk_gfort := $(shell which gfortran >/dev/null 2>&1 && echo 1 || echo 0)

ifeq ($(FC),ifort)
        FFLAGS += -O2
else ifeq ($(FC),ifx)
        FFLAGS += -O2
else ifeq ($(FC),gfortran)
        FFLAGS += -O2 -ffree-line-length-none
else
        ifeq ($(chk_ifort),1)
                FC = ifort
                FFLAGS += -O2
        else ifeq ($(chk_ifx),1)
                FC = ifx
                FFLAGS += -O2
        else ifeq ($(chk_gfort),1)
                FC = gfortran
                FFLAGS += -O2 -ffree-line-length-none
        else
                $(error No Fortran compiler found)
        endif
endif

$(info Fortran compiler : $(FC))

$(TRGT) : $(OBJ)
	$(FC) $(FFLAGS) -o $(EXEF) $(OBJ)
	mkdir -p ../bin
	cp $(EXEF) ../bin/
	rm -f *.mod
