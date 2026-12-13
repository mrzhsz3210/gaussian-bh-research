# Verifiable date and contents

This project uses two kinds of records.

1. The [input commitments](input-commitments.json) identify the two original working archives by name, size, entry count and SHA-256. The metadata includes the four project contributors. A DigiCert RFC 3161 token for this file was issued on **13 December 2026 at 09:05:00 UTC**. Only a message imprint and protocol metadata were sent to the timestamp service.
2. The public manifest at the repository root lists the files of this release. A second query and response bind that manifest to an independently signed time. The GitHub release time separately records public availability.

These receipts show that committed bytes existed by the indicated times, subject to validation of the timestamp authority. They do not prove original authorship, establish that an idea was first, or validate a mathematical statement.

## Verify

Use OpenSSL with a trusted CA bundle containing the relevant DigiCert root. The token carries the signing certificate and intermediates. Choose a trust store independently. Run these examples in the repository root and substitute the path to your own CA bundle.

~~~sh
python -B verify_files.py
openssl ts -reply -in record/input-commitments.digicert.tsr -text
openssl ts -verify -data record/input-commitments.json -in record/input-commitments.digicert.tsr -CAfile /path/to/ca-bundle.crt
openssl ts -verify -queryfile record/input-commitments.tsq -in record/input-commitments.digicert.tsr -CAfile /path/to/ca-bundle.crt
openssl ts -reply -in record/public-files.digicert.tsr -text
openssl ts -verify -data SHA256SUMS.txt -in record/public-files.digicert.tsr -CAfile /path/to/ca-bundle.crt
openssl ts -verify -queryfile record/public-files.tsq -in record/public-files.digicert.tsr -CAfile /path/to/ca-bundle.crt
~~~

The public manifest is UTF-8 with LF line endings. Use the exact bytes in the tagged release. To avoid self-reference it omits itself and its own query and response. It includes the input commitments and their query and response. A later edit to any covered file requires a new manifest and a new timestamp.

## Original inputs and public edition

The original input digests deliberately differ from the public bundle digest. The original archives remain with their holders. The first included a third-party article, so it is not redistributed. The public edition replaces that PDF with arXiv links, normalizes text line endings, adds project credit and AI disclosures, gives the two collections distinct folders and regenerates their checksums. A private-context reference in the introductory reader was made neutral. Small-screen formatting was adjusted in the two Chinese research readers. The mathematical arguments, computational inputs and source algorithms are preserved.

An independent reader can verify the public manifest and run the public mathematics checks without possession of the input archives. The input hashes can additionally be compared by anyone holding the originals. For the timestamp protocol see [RFC 3161](https://www.rfc-editor.org/rfc/rfc3161) and [DigiCert's TSA documentation](https://knowledge.digicert.com/general-information/rfc3161-compliant-time-stamp-authority-server).
