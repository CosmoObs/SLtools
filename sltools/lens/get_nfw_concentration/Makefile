TARGET = get_nfw_concentration
INTERFACE = get_nfw_concentration.i
WRAPFILE = $(TARGET)_wrap.c
WRAPOBJ = $(TARGET)_wrap.o
MODULE = _$(TARGET).so
PYMODULE = $(TARGET).py
SRCS = get_nfw_concentration.c rand.c
COBJS = $(SRCS:.c=.o)
SWIGOPT = -python
PYTHONBIN ?= python3
PYTHONINC = $(shell $(PYTHONBIN) -c "import sysconfig; print(sysconfig.get_path('include'))")

all: get_nfw_concentration

get_nfw_concentration: rand.c get_nfw_concentration.c
	$(CC) -Wall $(SRCS) -o $(TARGET) -lm
module_lnx: $(SRCS) $(INTERFACE)
	swig $(SWIGOPT) $(INTERFACE)
	gcc -Wall -fpic -c $(SRCS) $(WRAPFILE) -I"$(PYTHONINC)"
	gcc -lm -shared $(COBJS) $(WRAPOBJ) -o $(MODULE)

module_mac: $(SRCS) $(INTERFACE)
	swig $(SWIGOPT) $(INTERFACE)
	gcc -I"$(PYTHONINC)" -bundle -undefined dynamic_lookup $(SRCS) $(WRAPFILE) -o $(MODULE)

clean:
	@rm -f $(TARGET) $(WRAPFILE) $(WRAPOBJ) $(COBJS) $(MODULE) $(PYMODULE)

