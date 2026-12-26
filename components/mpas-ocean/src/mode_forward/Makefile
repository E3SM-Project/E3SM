.SUFFIXES: .F .o

OBJS = mpas_ocn_forward_mode.o \
       mpas_ocn_time_integration.o \
       mpas_ocn_time_integration_rk4.o \
       mpas_ocn_time_integration_si.o \
       mpas_ocn_time_integration_split.o \
       mpas_ocn_time_integration_lts.o \
       mpas_ocn_time_integration_fblts.o \
       mpas_ocn_time_integration_split_ab2.o \
       mpas_ocn_time_integration_btr_density.o \
       mpas_ocn_time_integration_btr_theta.o \
       mpas_ocn_time_integration_split_ab2_DFB.o \
       mpas_ocn_time_integration_ab3_thick_tracer.o \
       mpas_ocn_time_integration_split_ab3.o \
       mpas_ocn_time_integration_split_ab3_DFB.o \
       mpas_ocn_time_integration_split_explicit_DFB.o \
       mpas_ocn_sea_ice_load.o

all: forward_mode

forward_mode: $(OBJS) 

mpas_ocn_time_integration.o: mpas_ocn_time_integration_rk4.o \
	                         mpas_ocn_time_integration_si.o \
							 mpas_ocn_time_integration_split.o \
							 mpas_ocn_time_integration_lts.o \
							 mpas_ocn_time_integration_fblts.o \
							 mpas_ocn_time_integration_split_ab2.o \
							 mpas_ocn_time_integration_split_ab2_DFB.o \
							 mpas_ocn_time_integration_split_ab3.o \
							 mpas_ocn_time_integration_split_ab3_DFB.o \
							 mpas_ocn_time_integration_split_explicit_DFB.o \
							 mpas_ocn_sea_ice_load.o

mpas_ocn_time_integration_rk4.o: 

mpas_ocn_time_integration_si.o: 

mpas_ocn_time_integration_split.o: mpas_ocn_sea_ice_load.o

mpas_ocn_time_integration_split_ab2.o: mpas_ocn_sea_ice_load.o

mpas_ocn_time_integration_split_ab2_DFB.o: mpas_ocn_time_integration_btr_density.o \
                                           mpas_ocn_time_integration_btr_theta.o \
                                           mpas_ocn_sea_ice_load.o

mpas_ocn_time_integration_split_explicit_DFB.o: mpas_ocn_time_integration_btr_density.o \
                                                mpas_ocn_time_integration_btr_theta.o \
                                                mpas_ocn_sea_ice_load.o

mpas_ocn_sea_ice_load.o:

mpas_ocn_time_integration_lts.o:

mpas_ocn_time_integration_split_ab3.o: mpas_ocn_time_integration_ab3_thick_tracer.o \
                                       mpas_ocn_sea_ice_load.o

mpas_ocn_time_integration_split_ab3_DFB.o: mpas_ocn_time_integration_ab3_thick_tracer.o \
                                           mpas_ocn_time_integration_btr_density.o \
                                           mpas_ocn_time_integration_btr_theta.o \
                                           mpas_ocn_sea_ice_load.o

mpas_ocn_forward_mode.o: mpas_ocn_time_integration.o \
                         mpas_ocn_time_integration_rk4.o \
                         mpas_ocn_time_integration_si.o \
                         mpas_ocn_time_integration_split.o \
                         mpas_ocn_time_integration_lts.o \
					     mpas_ocn_time_integration_fblts.o \
                         mpas_ocn_time_integration_split_ab2.o \
                         mpas_ocn_time_integration_split_ab2_DFB.o \
                         mpas_ocn_time_integration_split_ab3.o \
                         mpas_ocn_time_integration_split_ab3_DFB.o \
                         mpas_ocn_time_integration_split_explicit_DFB.o

clean:
	$(RM) *.o *.mod *.f90

.F.o:
	$(RM) $@ $*.mod
ifeq "$(GEN_F90)" "true"
	$(CPP) $(CPPFLAGS) $(CPPINCLUDES) $< > $*.f90
	$(FC) $(FFLAGS) -c $*.f90 $(FCINCLUDES)
else
	$(FC) $(CPPFLAGS) $(FFLAGS) -c $*.F $(CPPINCLUDES) $(FCINCLUDES)
endif
