# Pure Python standard library, no third-party packages; needs Python 3.12
FROM ubuntu:24.04

ENV PATH=/usr/local/bin:/usr/local/sbin:/usr/sbin:/usr/bin:/sbin:/bin
COPY cli.py /usr/local/bin/chemo-rxn
RUN chmod +x /usr/local/bin/chemo-rxn

ENTRYPOINT ["chemo-rxn"]
CMD ["--help"]
