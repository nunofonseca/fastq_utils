VERSION=0.25.5
# Requires zlib >= 1.4 and samtools/htslib >= 1.25
CPPCHECK?=cppcheck
CPPCHECK_FLAGS?=--language=c --enable=warning,style,performance,portability --suppress=missingIncludeSystem --error-exitcode=1
SHELLCHECK?=shellcheck
SHELLCHECK_FLAGS?=
SH_FILES=sh/* install_deps.sh run_tests.sh tests/*.sh

all:
	make -C src clean
	make -C src


install:
	mkdir -p bin && make -C src install && cp sh/*.sh sh/fastq2bam bin

release:
	sed -i "s/#define VERSION.*/#define VERSION \"$(VERSION)\"/" src/*.c
	sed -i "s/#define VERSION.*/#define VERSION \"$(VERSION)\"/" src/*.h
	sed -i "s/^VERSION=.*/VERSION=\"$(VERSION)\"/" sh/*
	git pull && \
	git commit -m "New version $(VERSION)" . &&\
	git push &&\
	git tag -a "$(VERSION)" -m "New version $(VERSION)" &&\
	git push --follow-tags
#--tags

tests: FORCE
	./run_tests.sh

lint: lint-c lint-sh

lint-c: FORCE
	$(CPPCHECK) $(CPPCHECK_FLAGS) -Isrc src/*.c src/*.h

lint-sh: FORCE
	$(SHELLCHECK) $(SHELLCHECK_FLAGS) $(SH_FILES)

FORCE: 


