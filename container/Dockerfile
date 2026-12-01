# cojo_fast, built from source. From the repository root:
#   docker build -f container/Dockerfile -t cojo_fast .
#   docker run --rm -v "$PWD":/data cojo_fast --bfile /data/panel --cojo-file /data/gwas.ma --cojo-slct --out /data/result
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock rust-toolchain.toml ./
COPY src ./src
# selftest has three bundled cases compiled in
COPY tests/data ./tests/data
COPY tests/expected ./tests/expected
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/cojo_fast /usr/local/bin/cojo_fast
ENTRYPOINT ["cojo_fast"]
