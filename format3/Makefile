rootDir = ..
include ${rootDir}/include.mk
modObjDir = ${objDir}/format3

# liftmap and twobit64: the submodules, or sibling checkouts (see include.mk, which also
# has format3Libs and format3LDLIBS).  liftmap built with HTTP reads (HTTP=1, below) needs
# libcurl, linked when the library has it.  blockViz/inc: hal3BlockViz.cpp returns
# blockViz's structs.
inclSpec += -I${liftmapDir}/src -I${twobit64Dir}/src -I${rootDir}/blockViz/inc

# One binary, bin/hal, with a command per file (impl/cmd_*.cpp).  Everything but
# `hal convert` uses no HAL API and no HDF5; convert reads the old format through
# libHal, so it is built in only with hal3Hdf5=1 (the default).  hal3Hdf5=0 builds a
# hal with no HDF5 at all.
hal3Hdf5 ?= 1

libHal3_srcs = impl/hal3Manifest.cpp impl/hal3Store.cpp impl/hal3Likelihood.cpp impl/hal3Alignment.cpp impl/hal3Liftover.cpp impl/hal3BedLiftover.cpp impl/hal3Walk.cpp \
    impl/hal3Universal.cpp impl/hal3MafExport.cpp impl/hal3Columns.cpp impl/hal3Api.cpp impl/hal3Writer.cpp impl/hal3Cactus.cpp impl/hal3_c.cpp impl/hal3Update.cpp impl/hal3Cli.cpp \
    impl/hal3Segments.cpp impl/hal3BlockViz.cpp
libHal3_objs = ${libHal3_srcs:%.cpp=${modObjDir}/%.o}
cmd_srcs = impl/cmd_validate.cpp impl/cmd_liftover.cpp impl/cmd_paf.cpp impl/cmd_maf.cpp impl/cmd_fasta.cpp impl/cmd_stats.cpp impl/cmd_coverage.cpp impl/cmd_depth.cpp impl/cmd_mutations.cpp impl/cmd_pack.cpp impl/cmd_update.cpp impl/cmd_merge.cpp impl/cmd_import.cpp impl/cmd_likelihoods.cpp impl/cmd_wig.cpp impl/cmd_columns.cpp impl/cmd_4d.cpp
convert_srcs = impl/cmd_convert.cpp impl/hal3Convert.cpp
# halLiftover's BED reading and writing, used as is (they need nothing of libHal but
# halCommon's string helpers), compiled here so no HAL library is linked
halShared_srcs = ${rootDir}/liftover/impl/halBedLine.cpp ${rootDir}/liftover/impl/halBedScanner.cpp ${rootDir}/api/impl/halCommon.cpp
halShared_objs = $(addprefix ${modObjDir}/shared/,$(notdir ${halShared_srcs:%.cpp=%.o}))

ifeq (${hal3Hdf5},1)
hal_objs = ${modObjDir}/impl/hal_convert.o ${cmd_srcs:%.cpp=${modObjDir}/%.o} ${convert_srcs:%.cpp=${modObjDir}/%.o}
else
hal_objs = ${modObjDir}/impl/hal_core.o ${cmd_srcs:%.cpp=${modObjDir}/%.o}
endif

srcs = ${libHal3_srcs} ${cmd_srcs} ${convert_srcs}
objs = ${srcs:%.cpp=${modObjDir}/%.o} ${modObjDir}/impl/hal_convert.o ${modObjDir}/impl/hal_core.o
depends = ${srcs:%.cpp=%.depend} impl/hal.depend
progs = ${binDir}/hal
otherLibs = ${format3Libs}
LDLIBS += ${format3LDLIBS}

# a plain C++ compiler for linking without HDF5 (no h5c++ wrapper)
hal3CXX ?= c++

# HTTP(S) reads, through liftmap's libcurl backend: on when a program calling libcurl
# compiles and links with the compiler and flags that link bin/hal, so a -static build
# with no static libcurl leaves it off.  HTTP=1 or HTTP=0 decides instead.  (\043 is #,
# which make versions read differently inside a function call.)
ifeq ($(origin HTTP),undefined)
hal3LinkCXX = $(if $(filter 1,${hal3Hdf5}),${CXX} ${CXXFLAGS},${hal3CXX})
HTTP := $(shell d=$$(mktemp -d) && printf '\043include <curl/curl.h>\nint main() { return curl_easy_init() == 0; }\n' >$$d/t.cpp && \
          ${hal3LinkCXX} $$d/t.cpp -o $$d/t -lcurl ${LIBS} >/dev/null 2>&1 && echo 1 || echo 0; rm -rf $$d)
endif

all : libs progs
# liftmap and twobit64 with the libraries, so blockViz (built before format3) can link them
libs: ${libHal3} ${twobit64Dir}/libtwobit64.a ${liftmapDir}/libliftmap.a
progs: ${progs}

# liftmap and twobit64, built here.  liftmap is rebuilt whenever its sources or the HTTP
# choice change: the stamp holds the choice and is rewritten (so newer than the library)
# only when it changes.  It is written while the makefile is read, not by a rule, since
# include.mk's .SECONDARY makes make skip a missing stamp rather than create it.
liftmapHttpStamp = ${modObjDir}/liftmap.http
$(shell mkdir -p ${modObjDir} && { [ "$$(cat ${liftmapHttpStamp} 2>/dev/null)" = "${HTTP}" ] || echo "${HTTP}" >${liftmapHttpStamp}; })
${liftmapDir}/libliftmap.a: $(wildcard ${liftmapDir}/Makefile ${liftmapDir}/src/*.c ${liftmapDir}/src/*.h) ${liftmapHttpStamp}
	@test -f ${liftmapDir}/src/liftmap.h || { echo "format3 needs liftmap: git submodule update --init (or set liftmapDir)" >&2; false; }
	cd ${liftmapDir} && ${MAKE} -B libliftmap.a CFLAGS="-std=c99 -O2 -g" HTTP=${HTTP}
# twobit64 uses liftmap's headers (lmap_io), not its library
${twobit64Dir}/libtwobit64.a: $(wildcard ${twobit64Dir}/Makefile ${twobit64Dir}/src/*.c ${twobit64Dir}/src/*.h ${liftmapDir}/src/*.h)
	@test -f ${twobit64Dir}/src/twobit64.h || { echo "format3 needs twobit64: git submodule update --init (or set twobit64Dir)" >&2; false; }
	cd ${twobit64Dir} && ${MAKE} -B libtwobit64.a CFLAGS="-std=c99 -O2 -g" LIFTMAP_DIR=$(abspath ${liftmapDir})

# the command table, with and without convert
${modObjDir}/impl/hal_convert.o: impl/hal.cpp
	@mkdir -p $(dir $@)
	${CXX} -MM -MT $@ ${CXXFLAGS} ${inclSpec} -c $< >impl/hal.depend
	${CXX} ${CXXFLAGS} ${inclSpec} -DHAL3_CONVERT -c $< -o $@
${modObjDir}/impl/hal_core.o: impl/hal.cpp
	@mkdir -p $(dir $@)
	${CXX} ${CXXFLAGS} ${inclSpec} -c $< -o $@

ifeq (${hal3Hdf5},1)
${binDir}/hal: ${hal_objs} ${halShared_objs} ${format3Libs} ${libHal}
	@mkdir -p $(dir $@)
	${CXX} ${CXXFLAGS} -o $@ ${hal_objs} ${halShared_objs} ${format3Libs} ${libHal} ${LDLIBS}
else
${binDir}/hal: ${hal_objs} ${halShared_objs} ${format3Libs}
	@mkdir -p $(dir $@)
	${hal3CXX} -std=c++11 -o $@ ${hal_objs} ${halShared_objs} ${format3Libs} ${format3LDLIBS}
endif

${modObjDir}/shared/%.o: ${rootDir}/liftover/impl/%.cpp
	@mkdir -p $(dir $@)
	${CXX} ${CXXFLAGS} ${inclSpec} -c $< -o $@

${modObjDir}/shared/%.o: ${rootDir}/api/impl/%.cpp
	@mkdir -p $(dir $@)
	${CXX} ${CXXFLAGS} ${inclSpec} -c $< -o $@

clean :
	rm -f ${libHal3} ${objs} ${halShared_objs} ${progs} ${depends} ${binDir}/hal3PackTest ${liftmapHttpStamp}

${binDir}/hal3PackTest: tests/packTest.cpp ${format3Libs}
	@mkdir -p $(dir $@)
	${hal3CXX} -std=c++11 ${inclSpec} -o $@ $< ${format3Libs} ${format3LDLIBS}

test: all ${binDir}/hal3PackTest
	./tests/format3Test.sh ${binDir}

include ${rootDir}/rules.mk

# header dependencies, written by rules.mk as each object is compiled
-include ${depends}
