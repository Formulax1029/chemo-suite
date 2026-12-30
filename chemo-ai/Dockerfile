# Public reproducible build on the official python:3.12-slim
# Note: the original offline build used a debootstrap-generated ubuntu-local:24.04
# to bypass Docker Hub rate limits; dependencies and entry point are identical.
FROM python:3.12-slim

ENV DEBIAN_FRONTEND=noninteractive
ENV PATH=/app/.venv/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin

RUN python -m venv /app/.venv

# CPU-only PyTorch: CUDA dependencies would add roughly 6 GB
# Restricted networks: use --index-url https://ftp.sjtu.edu.cn/pytorch-wheels/cpu
RUN pip install --no-cache-dir --index-url https://download.pytorch.org/whl/cpu torch==2.16.0+cpu

# Restricted networks: add -i https://pypi.tuna.tsinghua.edu.cn/simple
RUN pip install --no-cache-dir chemprop==2.3.1 rdkit==2026.9.2 typer==0.30.1

# Trained weights are not distributed with the source; place best.pt at
# chemo-ai/ckpt/model_0/best.pt (or download it from a GitHub Release)
COPY ckpt/model_0/best.pt /app/ckpt/model_0/best.pt
COPY cli.py /usr/local/bin/chemo
RUN chmod +x /usr/local/bin/chemo

WORKDIR /data
ENTRYPOINT ["chemo"]
CMD ["--help"]
