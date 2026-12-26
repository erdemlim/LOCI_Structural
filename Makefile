# This is the Loci base directory.  Override for your local install, e.g.
#   export LOCI_BASE=~/local/loci/Loci-Linux-x86_64-mpic++-rel-4-0-p5
LOCI_BASE ?= /lustre/home/t23371/LOCI/Softwares/Loci-4.0-p5/Loci-Linux-x86_64-mpic++-rel-4-0-p5

# Object files.  NOTE: some sources are written incrementally across milestones;
# the build becomes complete once every listed .loci exists (see DESIGN_PLAN.md).
OBJS  =  main.o varFileInputs.o geom.o initialValues.o \
         displacement.o gradient.o update.o convergenceCheck.o stress.o plot.o \
         fixedDisp.o traction.o symmetryBC.o \
         linearSolverFSGS.o linearSolverLSGS.o linearSolverSGS.o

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
