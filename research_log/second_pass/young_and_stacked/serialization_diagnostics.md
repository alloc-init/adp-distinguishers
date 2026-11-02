# Historical serialization diagnostics

The two `plateau_joint_*_k1000.json.serialization_failure.txt` files preserve
partial output from an initial Python large-integer JSON serialization
failure. They are not valid JSON and are not rank certificates. The final
`.json` files were subsequently regenerated successfully and are the data
used by the research notes. The failure affected output serialization,
not the mathematical rank calculation.
