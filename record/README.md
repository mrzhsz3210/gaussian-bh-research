# Verifying the research records

An RFC 3161 timestamp binds a digest to a signed time. The GitHub release and Software Heritage visit record public availability separately. None of these records certifies who originated a result, authorship rank, mathematical correctness or peer review.

## What the signed data cover

- [First input record](input-commitments.json) · The hashes of two earlier research archives and the contributor names. DigiCert issued the token on 13 December 2026 at 09:05:00 UTC.
- [First public manifest](v1.0.0/README.md) · Exact copies of the manifest and receipt from the first tag. The original publication is retained.
- [Supplementary input record](supplement-input.json) · Archive hash, manifest hash and the four extra files found in the supplied ZIP. DigiCert signed its imprint on 14 December 2026 at 00:53:01 UTC. The four were outside the original manifest. These hashes identify the received files without retroactively extending the older record.
- [Second public manifest](v1.1.0/README.md) · Exact copies of the v1.1.0 public manifest, request and DigiCert token, signed on 14 December 2026 at 01:16:46 UTC.
- [Third public manifest](v1.2.0/README.md) · Exact copies of the v1.2.0 manifest, query and DigiCert response signed on 14 December 2026 at 03:39:05 UTC.
- [Fourth public manifest](v1.3.0/README.md) · Exact copies of the v1.3.0 manifest, query and DigiCert response signed on 14 December 2026 at 04:32:30 UTC.
- [December 14 input record](dawn-input.json) · The hash, size, contributors and two verified input manifests of the subsequently supplied research archive. DigiCert signed the imprint of this record on 14 December 2026 at 05:30:25 UTC.
- [Fifth public manifest](v1.4.0/README.md) · The v1.4.0 manifest and timestamp files, preserved byte for byte. The signed time is 14 December 2026 at 07:43:01 UTC.
- [Current public manifest](../SHA256SUMS.txt) · All distributed files except itself and the two files generated for its own signature. It covers the earlier records. The v1.5.0 public manifest and asset list use Sectigo RFC 3161 signatures. The eight earlier tokens retain their original DigiCert signatures. All digest lists use UTF-8 and LF.
- Separately downloaded release assets have their own digest list, request and signed response on the [release page](https://github.com/mrzhsz3210/gaussian-bh-research/releases/tag/v1.5.0). This list is generated after tagging.

Only file imprints and protocol metadata were sent to the timestamp service. The public release excludes raw input archives, copies of the third-party preprint, private paths and chat exports. Selected mathematical material was edited for clarity and verification, and some derivations were reconstructed. See the [pair supplement](../pairs/README.md), [v1.2.0 evidence](../bounds/README.md) and [v1.1.0 evidence](../advances/README.md). The v1.3.0 supplement used accessible summaries and a manuscript preview. The later input record belongs to v1.4.0. It does not establish the content of materials unavailable at the earlier time. For exact input and public file mappings see [the v1.4.0 audit](../certificates/audit.md).

## Check the files and signatures

Run the following from the extracted repository root. Supply an independently trusted CA bundle with the requisite DigiCert and Sectigo roots. The first command checks the file lists with the Python standard library. The second also checks all nine repository tokens against both the exact data and the original timestamp queries.

~~~sh
python -B verify_files.py
python -B verify_files.py --cafile /path/to/ca-bundle.crt
~~~

Use the optional --openssl argument to give the full path to the OpenSSL executable. For direct inspection of the newest pair use

~~~sh
openssl ts -reply -in record/public-files.sectigo.tsr -text
openssl ts -verify -data SHA256SUMS.txt -in record/public-files.sectigo.tsr -CAfile /path/to/ca-bundle.crt
openssl ts -verify -queryfile record/public-files.tsq -in record/public-files.sectigo.tsr -CAfile /path/to/ca-bundle.crt
~~~

See [RFC 3161](https://www.rfc-editor.org/rfc/rfc3161), [Sectigo’s timestamp service](https://www.sectigo.com/resource-library/time-stamping-server) and [DigiCert's TSA documentation](https://knowledge.digicert.com/general-information/rfc3161-compliant-time-stamp-authority-server). A modified tree must receive a new manifest and matching signature before it can be verified as a new version.
