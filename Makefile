##
# Serde test generator for Graupel
#
# @file
# @version 0.1

SUBDIRS := gcc-cpu nvhpc-cpu nvhpc-gpu

all clean: $(SUBDIRS) FORCE

$(SUBDIRS): FORCE
	$(MAKE) -C build-$@ $(MAKECMDGOALS)

# Make all the individual targets in the sub-directories available from the top
# level; as in, for instance, `make foo/my_program` or `make bar/clean`
$(foreach __dir__,$(SUBDIRS),$(__dir__)/%):
	@$(MAKE) -C 'build-$(@D)' '$(@F)'

FORCE:

# end
