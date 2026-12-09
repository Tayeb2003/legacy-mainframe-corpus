FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

RUN apt-get update && apt-get install -y --no-install-recommends \
    python3 python3-venv python3-pip git make curl ca-certificates \
    gfortran=4:13.2.0-7ubuntu1 gnucobol3=3.1.2-5.1ubuntu1 cloc=1.98-1 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /corpus
COPY requirements.lock /corpus/requirements.lock
RUN python3 -m venv /opt/venv \
    && /opt/venv/bin/pip install --no-cache-dir -r /corpus/requirements.lock

ARG SCC_SHA256=c7328436d3027f4357d3d7853f7dc3ac2bbcb4ca08f1adad91a27c593884079b
RUN curl -fsSL https://github.com/boyter/scc/releases/download/v4.1.0/scc_Linux_x86_64.tar.gz -o /tmp/scc.tgz \
    && echo "${SCC_SHA256}  /tmp/scc.tgz" | sha256sum -c - \
    && tar -xzf /tmp/scc.tgz -C /usr/local/bin scc \
    && rm /tmp/scc.tgz

ENV PATH="/opt/venv/bin:${PATH}" \
    SOURCE_DATE_EPOCH=1704067200
COPY . /corpus
CMD ["make", "verify"]
