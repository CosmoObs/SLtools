TARGET = compute_nfw_lens_parameters
INTERFACE = compute_nfw_lens_parameters.i
WRAPFILE = $(TARGET)_wrap.c
WRAPOBJ = $(TARGET)_wrap.o
MODULE = _$(TARGET).so
SRCS = compute_nfw_lens_parameters.cpp
COBJS = $(SRCS:.cpp=.o)
SWIGOPT = -python
PYTHONBIN ?= python3
PYTHONINC = $(shell $(PYTHONBIN) -c "import sysconfig; print(sysconfig.get_path('include'))")

all: compute_nfw_lens_parameters

compute_nfw_lens_parameters: compute_nfw_lens_parameters.cpp
	g++ -Wall -lm $(SRCS) -o $(TARGET)

module_lnx: $(SRCS) $(INTERFACE)
	swig $(SWIGOPT) $(INTERFACE)
	g++ -Wall -lm -fpic -c $(SRCS) $(WRAPFILE) -I"$(PYTHONINC)"
	g++ -shared $(COBJS) $(WRAPOBJ) -o $(MODULE)

module_mac: $(SRCS) $(INTERFACE)
	swig $(SWIGOPT) $(INTERFACE)
	g++ -I"$(PYTHONINC)" -bundle -undefined dynamic_lookup $(SRCS) $(WRAPFILE) -o $(MODULE)

clean: 
	@rm -f $(TARGET) $(WRAPFILE) $(WRAPOBJ) $(COBJS) $(MODULE) $(TARGET).py

