noinst_HEADERS = version.h gelfand.h lbinom.h sifs.h basic.h drt.h options.h readintegrals.h

if COMPLEX
else
bin_PROGRAMS = civecconsolidate civeccompare matrix2bin bin2smatrix bin2matrix bin4index readsifs cioverlap cis_slatergen cis_casida

endif



civecconsolidate_SOURCES = civecconsolidate.cc drt.cc gelfand.cc lbinom.cc
civeccompare_SOURCES = civeccompare.cc drt.cc gelfand.cc lbinom.cc
matrix2bin_SOURCES = matrix2bin.cc
bin2smatrix_SOURCES = bin2smatrix.cc
bin2matrix_SOURCES = bin2matrix.cc
bin4index_SOURCES = bin4index.cc
readsifs_SOURCES =  readsifs.cc  sifs.cc
cioverlap_SOURCES = cioverlap.cc drt.cc gelfand.cc lbinom.cc
cis_slatergen_SOURCES = cis_slatergen.cc
cis_casida_SOURCES = cis_casida.cc

nodist_civecconsolidate_SOURCES = version.cc
nodist_civeccompare_SOURCES = version.cc
nodist_matrix2bin_SOURCES = version.cc
nodist_bin2smatrix_SOURCES = version.cc
nodist_bin2matrix_SOURCES = version.cc
nodist_bin4index_SOURCES = version.cc
nodist_readsifs_SOURCES = version.cc
nodist_cioverlap_SOURCES = version.cc
nodist_cis_slatergen_SOURCES = version.cc
nodist_cis_casida_SOURCES = version.cc

CLEANFILES = version.cc
EXTRA_DIST = get_git_version 

#

AM_CXXFLAGS = -g
AM_CXXFLAGS += $(COMPLEXOPT) $(OPTIMIZEOPT) $(PROFILEOPT) $(DEBUGOPT) $(MATPTROPT)
AM_CXXFLAGS += -DFORTRAN_
AM_CXXFLAGS += $(CBLASOPT) $(CLAPACKOPT)
AM_CXXFLAGS += $(MKLOPT)
AM_CXXFLAGS += $(NLOPTOPT)
AM_CXXFLAGS += -fpermissive

LIBS += $(FLIBS) $(FCLIBS) $(MKLLIB) $(NLOPTLIB) $(LIBERTY) $(STATICOPT)

.PHONY: always
version.cc: always
	(cd $(srcdir) && ./get_git_version "$(DEBUGOPT) $(COMPLEXOPT)") >version.cc

