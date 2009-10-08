noinst_HEADERS = gelfand.h lbinom.h sifs.h basic.h drt.h options.h readintegrals.h

bin_PROGRAMS = civecconsolidate civeccompare matrix2bin bin2smatrix bin2matrix bin4index readsifs cioverlap cis_slatergen cis_casida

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

#
CXXFLAGS += -fno-omit-frame-pointer -O3 -g -fPIC -finline-limit=1000
CXXFLAGS += -DFORTRAN_

#remove this for production code efficiency
CXXFLAGS += -DDEBUG

CXXFLAGS += $(CBLASOPT) $(CLAPACKOPT)
LDFLAGS += $(CBLASLIB)
CXXFLAGS += $(TRACEBACKOPT)
LDFLAGS += $(TRACEBACKLIB)


