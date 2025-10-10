from setuptools import setup, find_packages

setup(
    name="DxFit",
    version='0.1.0',
    description="DxFit matches genetic disorders to EHR data",
    author="Rebecca Torene",
    author_email="ritorene@geisinger.edu",
    packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.6',
)