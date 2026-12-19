# C patches used in v3

| Patch | Applies to | What it adds |
|---|---|---|
| `class_v3.4.2_vtx_v3.patch` | CLASS v3.4.2 (https://github.com/lesgourg/class_public, tag v3.4.2) | the `VTX` fluid equation of state (`fluid_equation_of_state = VTX`; `vtx_form = 1` selects the rational law of the paper, Eq. 2), plus research options switched off in every v3 run (other `vtx_*` forms and an interacting-dark-energy option, `ide_Gamma`, default 0) |
| `hiclass_depth.patch` | hi_class (https://github.com/emiliobellini/hi_class_public, commit in `HICLASS_UPSTREAM_COMMIT`) | the same background as an expansion model (`expansion_model = depth`; `depth_form_smg = 1` selects the rational law) |

Apply from the top of a clean upstream checkout:

```sh
patch -p1 < class_v3.4.2_vtx_v3.patch      # in class_public-3.4.2/
patch -p1 < hiclass_depth.patch            # in hi_class_public/ at the commit above
```

Both patches were checked to apply cleanly to pristine upstream sources. The patched trees are also attached to the v3.0 release (`class_v3.4.2_vtx_v3_source.tar.gz`, `hiclass_depth_source.tar.gz`). They are byte-identical to the code that ran the chains. CLASS and hi_class are distributed under their own licences.
