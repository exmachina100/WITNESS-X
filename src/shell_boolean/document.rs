//! Revision-safe Boolean edits of one solid.
use super::{
    boolean_shells, boolean_shells_flush, boolean_solids_flush, CompoundBooleanError, NativeSolid,
    ShellBooleanError, ShellBooleanOptions, R,
};
use crate::{brep_boolean::NativeBooleanOperation, sewing::NativeHoledTrimShell};

/// A computed result bound to the exact revision it was previewed on.
#[derive(Clone, Debug, PartialEq)]
pub struct SolidProposal {
    revision: u64,
    base: NativeSolid,
    solid: NativeSolid,
}
impl SolidProposal {
    pub fn solid(&self) -> &NativeSolid {
        &self.solid
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
}

/// Immutable snapshots with preview, commit, undo and redo. Every accepted
/// change, undo and redo included, advances the revision.
#[derive(Clone, Debug)]
pub struct SolidShellDocument {
    solid: NativeSolid,
    revision: u64,
    past: Vec<NativeSolid>,
    future: Vec<NativeSolid>,
}
impl SolidShellDocument {
    pub fn new(shell: NativeHoledTrimShell) -> R<Self> {
        let solid = NativeSolid::single(shell, 0)?;
        let volume_mm3 = solid.measure().volume_mm3;
        if volume_mm3 <= 0. {
            return Err(ShellBooleanError::InvalidOperand {
                operand: 0,
                volume_mm3,
            });
        }
        Ok(Self {
            solid,
            revision: 0,
            past: vec![],
            future: vec![],
        })
    }
    /// Open an already constructed native solid, including closed cavities.
    /// Subsequent compound previews revalidate its signed shell nesting.
    pub fn from_solid(solid: NativeSolid) -> R<Self> {
        let volume_mm3 = solid.measure().volume_mm3;
        if !volume_mm3.is_finite() || volume_mm3 <= 0. {
            return Err(ShellBooleanError::InvalidOperand {
                operand: 0,
                volume_mm3,
            });
        }
        Ok(Self {
            solid,
            revision: 0,
            past: vec![],
            future: vec![],
        })
    }
    pub fn solid(&self) -> &NativeSolid {
        &self.solid
    }
    pub fn revision(&self) -> u64 {
        self.revision
    }
    /// Compute without changing anything. The current solid is the first
    /// operand and must be a single shell.
    pub fn preview(
        &self,
        tool: &NativeHoledTrimShell,
        operation: NativeBooleanOperation,
        options: ShellBooleanOptions,
    ) -> R<SolidProposal> {
        let [shell] = self.solid.shells() else {
            return Err(ShellBooleanError::MultipleShells);
        };
        Ok(SolidProposal {
            revision: self.revision,
            base: self.solid.clone(),
            solid: boolean_shells(shell, tool, operation, options)?,
        })
    }
    /// Preview an explicit tolerance-aware flush/contact edit. The
    /// original strict `preview` method remains unchanged.
    pub fn preview_flush(
        &self,
        tool: &NativeHoledTrimShell,
        operation: NativeBooleanOperation,
        options: ShellBooleanOptions,
    ) -> R<SolidProposal> {
        let [shell] = self.solid.shells() else {
            return Err(ShellBooleanError::MultipleShells);
        };
        Ok(SolidProposal {
            revision: self.revision,
            base: self.solid.clone(),
            solid: boolean_shells_flush(shell, tool, operation, options)?,
        })
    }
    /// Additive compound edit. The old single-shell methods keep their
    /// existing contract; this one accepts signed cavity and island shells.
    pub fn preview_solid_flush(
        &self,
        tool: &NativeSolid,
        operation: NativeBooleanOperation,
        options: ShellBooleanOptions,
    ) -> Result<SolidProposal, CompoundBooleanError> {
        Ok(SolidProposal {
            revision: self.revision,
            base: self.solid.clone(),
            solid: boolean_solids_flush(&self.solid, tool, operation, options)?,
        })
    }
    pub fn commit(&mut self, p: SolidProposal) -> R<()> {
        if p.revision != self.revision || p.base != self.solid {
            return Err(ShellBooleanError::StaleRevision {
                expected: p.revision,
                actual: self.revision,
            });
        }
        self.past.push(std::mem::replace(&mut self.solid, p.solid));
        self.future.clear();
        self.revision += 1;
        Ok(())
    }
    pub fn undo(&mut self) -> R<()> {
        let old = self.past.pop().ok_or(ShellBooleanError::NothingToUndo)?;
        self.future.push(std::mem::replace(&mut self.solid, old));
        self.revision += 1;
        Ok(())
    }
    pub fn redo(&mut self) -> R<()> {
        let new = self.future.pop().ok_or(ShellBooleanError::NothingToRedo)?;
        self.past.push(std::mem::replace(&mut self.solid, new));
        self.revision += 1;
        Ok(())
    }
}
