## @file ci.Dockerfile
# @brief Prepare the offline Linux build and test toolchain.
# @author Watson

FROM ubuntu:26.04
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      cmake ninja-build g++ clang libgtest-dev python3 \
    && rm -rf /var/lib/apt/lists/*
