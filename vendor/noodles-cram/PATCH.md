# noodles-cram 0.102.0, patched

Copied unchanged from crates.io (noodles-cram 0.102.0, MIT), except two changes. First, in
`src/io/reader/container/slice.rs`:

The MD5 check of a slice's reference part is skipped when that part contains byte 0. A reference
FASTA never contains byte 0. Byte 0 marks bases the program does not know, because only the
reference windows the tool reads are built into it. Such a slice is decoded anyway; read bases
copied from the unknown part are byte 0, and the tool refuses any read that contains byte 0
(error code: "CRAM needs the reference here"). Every slice that lies inside the known part is
checked against its MD5 as before, which also catches a CRAM made against another assembly.

With a reference FASTA the behaviour is unchanged.

Second change, in `src/record/sequence/iter.rs`: a substitution on a reference byte 0 decodes to
byte 0 (not to a base from the N row of the substitution matrix), so that the tool's check for
byte 0 also catches substituted bases outside the built-in part.
