UNAME_S := $(shell uname -s)

CPPFLAGS := $(CPPFLAGS) -DNDEBUG -pthread

CXX = g++
CXXFLAGS := $(CXXFLAGS) -O3 -fopenmp -ffast-math -msse -mfpmath=sse

LDFLAGS := $(LDFLAGS) -O3 -fopenmp -pthread -lpthread
ifeq ($(UNAME_S),Linux)
    LDFLAGS += -static
endif

HDRS = \
  src/alpha.h \
  src/bipal.h \
  src/cmds.h \
  src/countsort.h \
  src/fastaseqsource.h \
  src/fastq.h \
  src/fastqseqsource.h \
  src/fileseqsource.h \
  src/filetype.h \
  src/gobuff.h \
  src/linereader.h \
  src/lockobj.h \
  src/lockobjs.h \
  src/myopts.h \
  src/myutils.h \
  src/obj.h \
  src/objmgr.h \
  src/objtype.h \
  src/objtypes.h \
  src/omplock.h \
  src/seqdb.h \
  src/seqinfo.h \
  src/seqsource.h \
  src/sort.h \
  src/translator.h \
  src/xlat.h \

OBJS = \
  build-linux/alpha.o \
  build-linux/bicodons.o \
  build-linux/bipal.o \
  build-linux/dsdn.o \
  build-linux/endlessprob.o \
  build-linux/evolve_neutral.o \
  build-linux/fastaseqsource.o \
  build-linux/fastq.o \
  build-linux/fastqseqsource.o \
  build-linux/fileseqsource.o \
  build-linux/filetype.o \
  build-linux/freq3.o \
  build-linux/freq3afa.o \
  build-linux/getorfs_serratus.o \
  build-linux/kmer.o \
  build-linux/mutable.o \
  build-linux/phasim.o \
  build-linux/rotate_motif.o \
  build-linux/translate.o \
  build-linux/codes.o \
  build-linux/compos.o \
  build-linux/linereader.o \
  build-linux/lockobj.o \
  build-linux/objmgr.o \
  build-linux/reorf_main.o \
  build-linux/myutils.o \
  build-linux/seqdb.o \
  build-linux/seqdbfromfasta.o \
  build-linux/seqinfo.o \
  build-linux/seqsource.o \
  build-linux/translatede.o \
  build-linux/translator.o \
  build-linux/wobblemers.o \
  build-linux/wobblesim.o \

.PHONY: clean FORCE

bin/reorf : $(OBJS) | bin/
	$(CXX) $(LDFLAGS) $(OBJS) -o $@
	strip -d $@

bin/ build-linux/ :
	mkdir -p $@

src/gitver.h : FORCE
	python3 py/gitver.py src/gitver.h

build-linux/myutils.o : src/gitver.h

build-linux/%.o : src/%.cpp $(HDRS) | build-linux/
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

clean:
	-rm -rf build-linux/ bin/ src/gitver.h
