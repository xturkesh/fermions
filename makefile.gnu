# GNU toolchain build (gfortran + LAPACK/BLAS); the original makefile targets ifort + MKL.
#   make -f makefile.gnu          builds driver (src/main.f90) and driver_hp (src/main_hp.f90)
FC     = gfortran
FLAGS  = -O2 -J $(MODDIR) -I $(MODDIR)
LIBS   = -llapack -lblas
SRCDIR = src
LIBDIR = lib
OBJDIR := obj
MODDIR := mod

OBJS = $(OBJDIR)/expokit.o $(OBJDIR)/helper.o $(OBJDIR)/free_fermions.o

.PHONY: all clean
all: driver driver_hp

$(OBJDIR)/expokit.o: $(LIBDIR)/expokit.f | $(OBJDIR) $(MODDIR)
	$(FC) -O2 -std=legacy -w -o $@ -c $<

$(OBJDIR)/helper.o: $(SRCDIR)/helper.f90 | $(OBJDIR) $(MODDIR)
	$(FC) $(FLAGS) -o $@ -c $<

$(OBJDIR)/free_fermions.o: $(SRCDIR)/free_fermions.f90 $(OBJDIR)/helper.o
	$(FC) $(FLAGS) -o $@ -c $<

driver: $(OBJS) $(SRCDIR)/main.f90
	$(FC) $(FLAGS) -o $@ $(SRCDIR)/main.f90 $(OBJS) $(LIBS)

driver_hp: $(OBJS) $(SRCDIR)/main_hp.f90
	$(FC) $(FLAGS) -o $@ $(SRCDIR)/main_hp.f90 $(OBJS) $(LIBS)

$(OBJDIR):
	@mkdir -p $(OBJDIR)

$(MODDIR):
	@mkdir -p $(MODDIR)

clean:
	@rm -rf $(OBJDIR) $(MODDIR) driver driver_hp
