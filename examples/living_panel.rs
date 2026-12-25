use witness_x::Document;

fn main() -> Result<(), witness_x::Error> {
    let mut document = Document::new()?;
    let preview = document.preview_crown(37.0)?;
    println!("Preview: {:?}", preview.report());
    assert_eq!(document.revision(), 0);
    document.commit(preview)?;
    println!("Committed revision {}", document.revision());
    Ok(())
}
