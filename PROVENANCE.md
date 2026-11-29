# Provenance

Author: Ismayil Huseynzade. Working paper version 2.0, 27 November 2026.

This file records how to check that the files in this repository are the ones the author released, and that they existed on the date stated.

## What is marked

- The paper (paper/paper.pdf) carries a footer on every page with the author, year, title and repository address, and the same information in the PDF metadata (Author and Subject fields).
- Each figure in paper/figures carries a small credit line under the plot and Author, Copyright and Source fields in the PNG metadata.
- Each Python file in src/ and replication/ starts with a copyright line and an SPDX license identifier.

## Fingerprints and timestamp

- MANIFEST-SHA256.txt lists the SHA-256 fingerprint of every file in the release. Changing any file, even by one character, changes its fingerprint.
- If the file MANIFEST-SHA256.txt.ots is present, it is an OpenTimestamps proof for the manifest. OpenTimestamps anchors a fingerprint in the Bitcoin blockchain through public calendar servers. It proves that the manifest, and therefore every file listed in it, existed no later than the time of the anchoring block. It reveals nothing about the content of the files. The proof can be created at opentimestamps.org or with the ots command-line client.

## How to verify

From the repository root:

    sha256sum -c MANIFEST-SHA256.txt
    pip install opentimestamps-client
    ots verify MANIFEST-SHA256.txt.ots

The first command checks that the files match the release. If the timestamp proof is present, the third command reports the date at which the manifest was anchored. A proof is complete a few hours after it is created; until then ots reports it as pending.

## Licences

Code: MIT (see LICENSE). Paper, figures and notes: CC BY 4.0. Data in archive/data: see archive/data/README.md for the original sources and their licences (World Bank Global Economic Monitor, CC BY 4.0).
