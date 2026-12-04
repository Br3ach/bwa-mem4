use std::collections::HashSet;
use std::fs::{OpenOptions, Permissions};
use std::io::{self, Read, Write};
use std::path::Path;

use bwa_core::{Error, Result};

use super::{sibling, AnnRec};
use crate::bntseq::alt_names;

pub(super) fn prepare(
    fasta: &Path,
    prefix: &Path,
    explicit: Option<&Path>,
    anns: &[AnnRec],
) -> Result<()> {
    let adjacent = sibling(fasta, "alt");
    let source = explicit.unwrap_or(&adjacent);
    let destination = sibling(prefix, "alt");
    let Some((bytes, permissions)) = read_sidecar(source)? else {
        if explicit.is_some() {
            return Err(Error::Other(format!(
                "ALT input does not exist: {}",
                source.display()
            )));
        }
        return match destination.symlink_metadata() {
            Ok(_) => Err(Error::Other(format!(
                "output exists: {}; use --alt with its path if it is the verified sidecar for this reference",
                destination.display()
            ))),
            Err(error) if error.kind() == io::ErrorKind::NotFound => Ok(()),
            Err(error) => Err(error.into()),

        };
    };

    let contigs: HashSet<_> = anns.iter().map(|record| record.name.as_bytes()).collect();
    if !alt_names(&bytes).any(|name| contigs.contains(name)) {
        return Err(Error::IndexFormat(format!(
            "{}: ALT sidecar names none of the reference contigs",
            source.display()
        )));
    }

    // Never open the destination for writing. Equal bytes cover an in-place sidecar, symlink
    // or hard-link alias, and a complete copy already installed by the caller.
    if let Some((existing, _)) = read_sidecar(&destination)? {
        return if bytes == existing {
            Ok(())
        } else {
            Err(Error::Other(format!(
                "ALT output exists with different contents: {}",
                destination.display()
            )))
        };
    }

    let directory = destination.parent().unwrap_or_else(|| Path::new("."));
    let mut staged = tempfile::Builder::new()
        .prefix(".bwa-alt-")
        .tempfile_in(directory)?;
    staged.write_all(&bytes)?;
    staged.flush()?;
    // On Unix the staged file stays private while being written. Preserve source access bits only.
    #[cfg(unix)]
    {
        set_copy_permissions(staged.as_file(), &permissions)?;
    }
    #[cfg(not(unix))]
    let _ = permissions;
    staged
        .persist_noclobber(&destination)
        .map_err(|error| error.error)?;
    Ok(())
}

fn read_sidecar(path: &Path) -> Result<Option<(Vec<u8>, Permissions)>> {
    match path.symlink_metadata() {
        Ok(_) => {}
        Err(error) if error.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(error) => return Err(error.into()),
    }

    let mut options = OpenOptions::new();
    options.read(true);
    // Inspect the opened descriptor. The nonblocking open prevents a FIFO substituted
    // between lookup and open from blocking the builder while it holds both markers.
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NONBLOCK);
    }
    let mut file = options.open(path)?;
    let metadata = file.metadata()?;
    if !metadata.is_file() {
        return Err(Error::Other(format!(
            "ALT sidecar is not a regular file: {}",
            path.display()
        )));
    }
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    Ok(Some((bytes, metadata.permissions())))
}

#[cfg(unix)]
fn set_copy_permissions(file: &std::fs::File, source: &Permissions) -> io::Result<()> {
    use std::os::unix::fs::PermissionsExt;
    file.set_permissions(Permissions::from_mode((source.mode() & 0o666) | 0o400))
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    #[test]
    fn copied_alt_keeps_owner_read_for_group_readable_source() {
        let staged = tempfile::NamedTempFile::new().unwrap();
        let source_mode = Permissions::from_mode(0o040);
        set_copy_permissions(staged.as_file(), &source_mode).unwrap();
        assert_eq!(
            staged.as_file().metadata().unwrap().permissions().mode() & 0o777,
            0o440
        );
        assert!(std::fs::File::open(staged.path()).is_ok());
    }
}
