//! Standalone disposable native application protocol: first stdin JSON
//! line opens immutable sources, subsequent lines dispatch one command
//! each. One reply JSON line per input, no production document writes.
#[cfg(not(target_arch = "wasm32"))]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use std::io::{self, BufRead, Write};
    use witness_x_surfacing_adapter::native_3dx_dispatch::{
        Native3dxDispatchCommand, Native3dxDispatchRequest, Native3dxDispatcher,
        NATIVE_3DX_DISPATCH_VERSION,
    };
    let mut lines = io::stdin().lock().lines();
    let mut stdout = io::stdout().lock();
    let Some(first) = lines.next() else {
        return Ok(());
    };
    let first = first?;
    let mut session = match Native3dxDispatcher::open_json(&first) {
        Ok(session) => session,
        Err(error) => {
            writeln!(
                stdout,
                "{}",
                serde_json::json!({"status":"refused","schema_version":NATIVE_3DX_DISPATCH_VERSION,"error":error})
            )?;
            stdout.flush()?;
            return Ok(());
        }
    };
    let reply = session.dispatch(Native3dxDispatchRequest {
        schema_version: NATIVE_3DX_DISPATCH_VERSION,
        command: Native3dxDispatchCommand::Snapshot,
    });
    writeln!(stdout, "{}", serde_json::to_string(&reply)?)?;
    stdout.flush()?;
    for line in lines {
        writeln!(stdout, "{}", session.dispatch_json(&line?))?;
        stdout.flush()?;
    }
    Ok(())
}
#[cfg(target_arch = "wasm32")]
fn main() {}
