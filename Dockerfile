# syntax=docker/dockerfile:1

# ---------- 阶段 1：构建 C++ 求解器（普通 g++ -O2 构建） ----------
FROM python:3.11-slim-bookworm AS builder

RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ make ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build

# 先拷贝构建文件与源码（本项目 C++ 为单文件，无需第三方依赖）
COPY Makefile ./
COPY cpp/ ./cpp/
RUN make clean && make CXXFLAGS="-std=c++17 -O2 -Wall -Wextra -Wpedantic" \
    && ls -l /build/cable_solver

# ---------- 阶段 2：精简运行镜像 ----------
FROM python:3.11-slim-bookworm AS runtime

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    CABLE_SOLVER=/usr/local/bin/cable_solver \
    HOST=0.0.0.0 \
    PORT=5000

WORKDIR /app

# C++ 数值核（普通构建；细档进程峰值 RSS 约 5 MiB，远低于 64 MiB）
COPY --from=builder /build/cable_solver /usr/local/bin/cable_solver

# Python 依赖（Flask）
COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

# 网页与后端
COPY app.py ./
COPY templates/ ./templates/
COPY static/ ./static/

EXPOSE 5000

HEALTHCHECK --interval=10s --timeout=5s --start-period=8s --retries=5 \
    CMD python -c "import urllib.request,sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:5000/healthz', timeout=3).status == 200 else 1)"

# 容器内也可直接运行 C++ 自测：docker compose exec cable-web cable_solver selftest
CMD ["python", "app.py"]
