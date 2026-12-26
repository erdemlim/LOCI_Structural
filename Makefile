# Loci installation (the directory that holds Loci.conf).  Set it for your machine:
#   export LOCI_BASE=/path/to/loci      or      make LOCI_BASE=/path/to/loci
LOCI_BASE ?= $(HOME)/local/loci

# Object files
OBJS  =  main.o varFileInputs.o geom.o initialValues.o \
         displacement.o gradient.o update.o convergenceCheck.o stress.o plot.o \
         fixedDisp.o traction.o symmetryBC.o \
         linearSolverFSGS.o linearSolverSGS.o

# Name of the compiled program
TARGET = solid

INCLUDES = -I./include

#############################################################################
# No changes needed below this line

include $(LOCI_BASE)/Loci.conf

default:
	$(MAKE) $(TARGET)

$(TARGET): $(OBJS)
	$(LD) -o $(TARGET) $(OBJS) $(LOCAL_LIBS) $(LIBS) $(LDFLAGS)

clean:
	rm -fr $(OBJS) $(TARGET)

# Junk files created while editing and running cases
JUNK = $(wildcard *~) $(wildcard crash_dump.*)  core debug output $(wildcard .schedule*)
# ".cc" files created from .loci files
LOCI_INTERMEDIATE_FILES = $(subst .loci,.cc, $(wildcard *.loci) )

distclean:
	rm -fr $(OBJS) $(TARGET) $(JUNK) $(LOCI_INTERMEDIATE_FILES) $(DEPEND_FILES)

DEPEND_FILES=$(subst .o,.d,$(OBJS))

#include automatically generated dependencies
-include $(DEPEND_FILES)
