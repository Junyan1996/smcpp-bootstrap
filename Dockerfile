FROM rust:1.85-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends musl-tools \
    && rm -rf /var/lib/apt/lists/* \
    && rustup target add x86_64-unknown-linux-musl
WORKDIR /src
COPY Cargo.toml ./
COPY src ./src
RUN cargo build --release --target x86_64-unknown-linux-musl

FROM terhorst/smcpp:version-1.15.4
LABEL org.opencontainers.image.source="https://github.com/Junyan1996/smcpp-bootstrap"
COPY --from=build /src/target/x86_64-unknown-linux-musl/release/smcpp-bootstrap /usr/local/bin/smcpp-bootstrap
ENV MPLBACKEND=Agg
WORKDIR /data
ENTRYPOINT ["/usr/local/bin/smcpp-bootstrap"]
CMD ["--help"]
