from setuptools import Extension, setup

setup(
    name="VDmod",
    version="1.0",
    description="Velocity-dispersion integral for the radial anisotropy model",
    packages=[],
    ext_modules=[
        Extension(
            "VDmod",
            sources=["VDmodmodule.c", "libVDIntegral.c"],
            depends=["VDIntegral.h"],
            libraries=["cuba", "m"],
        )
    ],
)
