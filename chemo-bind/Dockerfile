# Pure Python standard library (hand-written CART / random forest), no third-party packages
FROM ubuntu:24.04

ENV PATH=/usr/local/bin:/usr/local/sbin:/usr/sbin:/usr/bin:/sbin:/bin
COPY cli.py /usr/local/bin/chemo-bind
RUN chmod +x /usr/local/bin/chemo-bind

ENTRYPOINT ["chemo-bind"]
CMD ["--help"]
