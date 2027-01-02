use std::io;
use std::io::Write;

use crate::cli::args::OutputFormat;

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
