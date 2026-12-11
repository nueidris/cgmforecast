write_store_zip <- function(zip_path, base_dir, rel_files) {
  u16 <- function(x) {
    writeBin(as.integer(x), raw(), size = 2L, endian = "little")
  }
  u32 <- function(x) {
    v <- as.numeric(x)
    as.raw(c(
      v %% 256,
      floor(v / 256) %% 256,
      floor(v / 65536) %% 256,
      floor(v / 16777216) %% 256
    ))
  }
  crc32_raw <- function(bytes) {
    crc <- bitwNot(0L)
    for (b in as.integer(bytes)) {
      crc <- bitwXor(crc, b)
      for (k in 1:8) {
        if (bitwAnd(crc, 1L) != 0L) {
          crc <- bitwXor(bitwShiftR(crc, 1L), as.integer(-306674912))
        } else {
          crc <- bitwShiftR(crc, 1L)
        }
      }
    }
    res <- bitwNot(crc)
    if (res < 0) as.numeric(res) + 4294967296 else as.numeric(res)
  }

  local_parts <- list()
  central_parts <- list()
  offset <- 0
  for (i in seq_along(rel_files)) {
    rel <- rel_files[[i]]
    fp <- file.path(base_dir, rel)
    data_raw <- readBin(fp, "raw", n = file.info(fp)$size)
    name_raw <- charToRaw(rel)
    crc <- crc32_raw(data_raw)
    sz <- length(data_raw)

    lh <- c(
      as.raw(c(0x50, 0x4b, 0x03, 0x04)),
      u16(20),
      u16(0),
      u16(0),
      u16(0),
      u16(0),
      u32(crc),
      u32(sz),
      u32(sz),
      u16(length(name_raw)),
      u16(0),
      name_raw,
      data_raw
    )
    cd <- c(
      as.raw(c(0x50, 0x4b, 0x01, 0x02)),
      u16(20),
      u16(20),
      u16(0),
      u16(0),
      u16(0),
      u16(0),
      u32(crc),
      u32(sz),
      u32(sz),
      u16(length(name_raw)),
      u16(0),
      u16(0),
      u16(0),
      u16(0),
      u32(0),
      u32(offset),
      name_raw
    )
    local_parts[[i]] <- lh
    central_parts[[i]] <- cd
    offset <- offset + length(lh)
  }
  cd_raw <- unlist(central_parts, use.names = FALSE)
  eocd <- c(
    as.raw(c(0x50, 0x4b, 0x05, 0x06)),
    u16(0),
    u16(0),
    u16(length(rel_files)),
    u16(length(rel_files)),
    u32(length(cd_raw)),
    u32(offset),
    u16(0)
  )
  writeBin(c(unlist(local_parts, use.names = FALSE), cd_raw, eocd), zip_path)
}
