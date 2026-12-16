import Lake
open Lake DSL

package bourin_hiai_cert where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib BourinHiaiCert where

lean_lib AuditAxioms where
