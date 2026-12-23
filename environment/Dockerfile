# The first stage simulates the example recordings; only the recordings go into the final image.
FROM python:3.11-slim AS examples
RUN pip install --no-cache-dir numpy==2.2.6
COPY build /build
RUN python /build/make_examples.py /examples

FROM python:3.11-slim
RUN pip install --no-cache-dir pytest==8.3.4 numpy==2.2.6
WORKDIR /app
COPY app /app
COPY --from=examples /examples /app/examples
