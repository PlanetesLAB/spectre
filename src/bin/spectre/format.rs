use std::io;
use std::io::Write;

use crate::args::OutputFormat;

#[derive(Clone, Copy, Debug)]
pub struct Column {
    pub label: &'static str,
    pub tsv: &'static str,
    pub right_align: bool,
}

pub struct Table {
    pub source: String,
    pub note: Option<String>,
    pub columns: Vec<Column>,
    pub rows: Vec<Vec<String>>,
}

impl Table {
    pub fn write(&self, format: OutputFormat, writer: &mut impl Write) -> io::Result<()> {
        match format {
            OutputFormat::Table => self.write_aligned(writer),
            OutputFormat::Tsv => self.write_tsv(writer),
        }
    }

    fn write_tsv(&self, writer: &mut impl Write) -> io::Result<()> {
        if let Some(note) = &self.note {
            writeln!(writer, "# note: {note}")?;
        }
        writeln!(writer, "# source: {}", self.source)?;
        for (index, column) in self.columns.iter().enumerate() {
            if index > 0 {
                write!(writer, "\t")?;
            }
            write!(writer, "{}", column.tsv)?;
        }
        writeln!(writer)?;
        for row in &self.rows {
            for (index, cell) in row.iter().enumerate() {
                if index > 0 {
                    write!(writer, "\t")?;
                }
                write!(writer, "{cell}")?;
            }
            writeln!(writer)?;
        }
        Ok(())
    }

    fn write_aligned(&self, writer: &mut impl Write) -> io::Result<()> {
        let mut widths: Vec<usize> = self
            .columns
            .iter()
            .map(|column| column.label.len())
            .collect();
        for row in &self.rows {
            for (width, cell) in widths.iter_mut().zip(row) {
                *width = (*width).max(cell.len());
            }
        }

        if let Some(note) = &self.note {
            writeln!(writer, "Note: {note}")?;
        }
        writeln!(writer, "Source: {}", self.source)?;
        for (index, (column, &width)) in self.columns.iter().zip(&widths).enumerate() {
            if index > 0 {
                write!(writer, "  ")?;
            }
            if column.right_align {
                write!(writer, "{:>width$}", column.label)?;
            } else {
                write!(writer, "{:<width$}", column.label)?;
            }
        }
        writeln!(writer)?;

        for (index, &width) in widths.iter().enumerate() {
            if index > 0 {
                write!(writer, "  ")?;
            }
            for _ in 0..width {
                write!(writer, "-")?;
            }
        }
        writeln!(writer)?;

        for row in &self.rows {
            for (index, ((cell, column), &width)) in
                row.iter().zip(&self.columns).zip(&widths).enumerate()
            {
                if index > 0 {
                    write!(writer, "  ")?;
                }
                if column.right_align {
                    write!(writer, "{cell:>width$}")?;
                } else {
                    write!(writer, "{cell:<width$}")?;
                }
            }
            writeln!(writer)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::args::OutputFormat;

    use super::{Column, Table};

    fn sample_table() -> Table {
        Table {
            source: "LIDA (11_15.0K.txt)".to_owned(),
            note: None,
            columns: vec![
                Column {
                    label: "wavenumber (cm^-1)",
                    tsv: "wavenumber_cm_inv",
                    right_align: true,
                },
                Column {
                    label: "absorbance",
                    tsv: "absorbance",
                    right_align: true,
                },
            ],
            rows: vec![
                vec!["400".to_owned(), "0.012".to_owned()],
                vec!["1200.5".to_owned(), "0.5".to_owned()],
            ],
        }
    }

    #[test]
    fn writes_tsv_with_source_header_and_units() {
        let mut output = Vec::new();
        sample_table().write(OutputFormat::Tsv, &mut output).unwrap();
        let text = String::from_utf8(output).unwrap();
        assert_eq!(
            text,
            "# source: LIDA (11_15.0K.txt)\n\
             wavenumber_cm_inv\tabsorbance\n\
             400\t0.012\n\
             1200.5\t0.5\n"
        );
    }

    #[test]
    fn writes_aligned_table_with_source_header_and_units() {
        let mut output = Vec::new();
        sample_table()
            .write(OutputFormat::Table, &mut output)
            .unwrap();
        let text = String::from_utf8(output).unwrap();
        assert_eq!(
            text,
            concat!(
                "Source: LIDA (11_15.0K.txt)\n",
                "wavenumber (cm^-1)  absorbance\n",
                "------------------  ----------\n",
                "               400       0.012\n",
                "            1200.5         0.5\n",
            )
        );
    }

    #[test]
    fn writes_optional_resolution_note_in_table_and_tsv() {
        let mut table = sample_table();
        table.note = Some("resolved \"CO\" to \"co.dat\"".to_owned());

        let mut aligned = Vec::new();
        table.write(OutputFormat::Table, &mut aligned).unwrap();
        assert!(
            String::from_utf8(aligned)
                .unwrap()
                .starts_with("Note: resolved \"CO\" to \"co.dat\"\nSource: ")
        );

        let mut tsv = Vec::new();
        table.write(OutputFormat::Tsv, &mut tsv).unwrap();
        assert!(
            String::from_utf8(tsv)
                .unwrap()
                .starts_with("# note: resolved \"CO\" to \"co.dat\"\n# source: ")
        );
    }
}
