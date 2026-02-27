#!/usr/bin/env python3
"""
Gene Database Management System
================================
A SQLite-based relational database for storing and querying gene, protein,
and expression data. Features CRUD operations, complex JOIN queries,
summary reports, and an interactive menu-driven interface.

Tables:
  - organisms:       species information
  - genes:           gene records with genomic coordinates
  - proteins:        protein products linked to genes
  - gene_expression: expression levels across tissues and conditions
"""

import argparse
import csv
import os
import sqlite3
import sys
from typing import Optional


# ---------------------------------------------------------------------------
# Database schema
# ---------------------------------------------------------------------------

SCHEMA_SQL = """
CREATE TABLE IF NOT EXISTS organisms (
    organism_id   INTEGER PRIMARY KEY AUTOINCREMENT,
    name          TEXT NOT NULL UNIQUE,
    common_name   TEXT,
    taxonomy_id   TEXT
);

CREATE TABLE IF NOT EXISTS genes (
    gene_id       TEXT PRIMARY KEY,
    gene_name     TEXT NOT NULL,
    organism_id   INTEGER NOT NULL,
    chromosome    TEXT NOT NULL,
    start_pos     INTEGER NOT NULL,
    end_pos       INTEGER NOT NULL,
    strand        TEXT CHECK(strand IN ('+', '-')) DEFAULT '+',
    description   TEXT,
    FOREIGN KEY (organism_id) REFERENCES organisms(organism_id)
);

CREATE TABLE IF NOT EXISTS proteins (
    protein_id      TEXT PRIMARY KEY,
    gene_id         TEXT NOT NULL,
    protein_name    TEXT NOT NULL,
    length          INTEGER,
    molecular_weight REAL,
    function_desc   TEXT,
    FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
);

CREATE TABLE IF NOT EXISTS gene_expression (
    expression_id    INTEGER PRIMARY KEY AUTOINCREMENT,
    gene_id          TEXT NOT NULL,
    tissue           TEXT NOT NULL,
    expression_level REAL NOT NULL,
    condition        TEXT DEFAULT 'Normal',
    FOREIGN KEY (gene_id) REFERENCES genes(gene_id)
);

CREATE INDEX IF NOT EXISTS idx_genes_organism ON genes(organism_id);
CREATE INDEX IF NOT EXISTS idx_proteins_gene ON proteins(gene_id);
CREATE INDEX IF NOT EXISTS idx_expression_gene ON gene_expression(gene_id);
CREATE INDEX IF NOT EXISTS idx_expression_tissue ON gene_expression(tissue);
"""

# Mapping from organism full names to (common_name, taxonomy_id)
ORGANISM_INFO: dict[str, tuple[str, str]] = {
    "Homo sapiens": ("Human", "9606"),
    "Mus musculus": ("Mouse", "10090"),
    "Drosophila melanogaster": ("Fruit fly", "7227"),
    "Arabidopsis thaliana": ("Thale cress", "3702"),
}


# ---------------------------------------------------------------------------
# Database connection and initialization
# ---------------------------------------------------------------------------

def get_db_path() -> str:
    """Return the default database file path."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    return os.path.join(project_dir, "output", "gene_database.db")


def get_data_dir() -> str:
    """Return the path to the data directory."""
    script_dir = os.path.dirname(os.path.abspath(__file__))
    project_dir = os.path.dirname(script_dir)
    return os.path.join(project_dir, "data")


def connect_db(db_path: str) -> sqlite3.Connection:
    """Create a connection to the SQLite database.

    Args:
        db_path: Path to the database file.

    Returns:
        sqlite3.Connection object.
    """
    # Ensure the output directory exists
    db_dir = os.path.dirname(db_path)
    if db_dir:
        os.makedirs(db_dir, exist_ok=True)

    conn = sqlite3.connect(db_path)
    conn.execute("PRAGMA foreign_keys = ON")
    conn.row_factory = sqlite3.Row
    return conn


def create_tables(conn: sqlite3.Connection) -> None:
    """Create all database tables if they don't exist.

    Args:
        conn: Active database connection.
    """
    conn.executescript(SCHEMA_SQL)
    conn.commit()
    print("  Tables created successfully.")


# ---------------------------------------------------------------------------
# Data loading from CSV
# ---------------------------------------------------------------------------

def load_organisms(conn: sqlite3.Connection) -> dict[str, int]:
    """Insert organisms and return a name -> organism_id mapping.

    Args:
        conn: Active database connection.

    Returns:
        Dictionary mapping organism name to organism_id.
    """
    mapping: dict[str, int] = {}
    for name, (common, tax_id) in ORGANISM_INFO.items():
        try:
            conn.execute(
                "INSERT OR IGNORE INTO organisms (name, common_name, taxonomy_id) VALUES (?, ?, ?)",
                (name, common, tax_id),
            )
        except sqlite3.IntegrityError:
            pass

    conn.commit()

    cursor = conn.execute("SELECT organism_id, name FROM organisms")
    for row in cursor:
        mapping[row["name"]] = row["organism_id"]

    return mapping


def load_genes_csv(conn: sqlite3.Connection, filepath: str,
                   org_map: dict[str, int]) -> int:
    """Load gene data from a CSV file into the genes table.

    Args:
        conn: Active database connection.
        filepath: Path to the genes CSV file.
        org_map: Organism name -> organism_id mapping.

    Returns:
        Number of genes loaded.
    """
    count = 0
    with open(filepath, "r") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            organism_name = row["organism"]
            organism_id = org_map.get(organism_name)
            if organism_id is None:
                print(f"  WARNING: Unknown organism '{organism_name}', skipping gene {row['gene_id']}")
                continue

            try:
                conn.execute(
                    """INSERT OR REPLACE INTO genes
                       (gene_id, gene_name, organism_id, chromosome, start_pos, end_pos, strand, description)
                       VALUES (?, ?, ?, ?, ?, ?, ?, ?)""",
                    (row["gene_id"], row["gene_name"], organism_id,
                     row["chromosome"], int(row["start_pos"]), int(row["end_pos"]),
                     row["strand"], row["description"]),
                )
                count += 1
            except (sqlite3.Error, ValueError) as exc:
                print(f"  WARNING: Could not load gene {row['gene_id']}: {exc}")

    conn.commit()
    return count


def load_proteins_csv(conn: sqlite3.Connection, filepath: str) -> int:
    """Load protein data from a CSV file into the proteins table.

    Args:
        conn: Active database connection.
        filepath: Path to the proteins CSV file.

    Returns:
        Number of proteins loaded.
    """
    count = 0
    with open(filepath, "r") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            try:
                conn.execute(
                    """INSERT OR REPLACE INTO proteins
                       (protein_id, gene_id, protein_name, length, molecular_weight, function_desc)
                       VALUES (?, ?, ?, ?, ?, ?)""",
                    (row["protein_id"], row["gene_id"], row["protein_name"],
                     int(row["length"]), float(row["molecular_weight"]),
                     row["function_desc"]),
                )
                count += 1
            except (sqlite3.Error, ValueError) as exc:
                print(f"  WARNING: Could not load protein {row['protein_id']}: {exc}")

    conn.commit()
    return count


def load_expression_csv(conn: sqlite3.Connection, filepath: str) -> int:
    """Load expression data from a CSV file into the gene_expression table.

    Args:
        conn: Active database connection.
        filepath: Path to the expression CSV file.

    Returns:
        Number of expression records loaded.
    """
    count = 0
    with open(filepath, "r") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            try:
                conn.execute(
                    """INSERT INTO gene_expression
                       (gene_id, tissue, expression_level, condition)
                       VALUES (?, ?, ?, ?)""",
                    (row["gene_id"], row["tissue"],
                     float(row["expression_level"]), row["condition"]),
                )
                count += 1
            except (sqlite3.Error, ValueError) as exc:
                print(f"  WARNING: Could not load expression record: {exc}")

    conn.commit()
    return count


def initialize_database(conn: sqlite3.Connection) -> None:
    """Create tables and load all sample data from CSV files.

    Args:
        conn: Active database connection.
    """
    data_dir = get_data_dir()

    print("\n--- Initializing Database ---")
    create_tables(conn)

    # Load organisms first (needed for foreign keys)
    print("  Loading organisms...")
    org_map = load_organisms(conn)
    print(f"    {len(org_map)} organisms loaded.")

    # Load genes
    genes_path = os.path.join(data_dir, "genes.csv")
    if os.path.isfile(genes_path):
        print("  Loading genes...")
        count = load_genes_csv(conn, genes_path, org_map)
        print(f"    {count} genes loaded.")
    else:
        print(f"  WARNING: {genes_path} not found.")

    # Load proteins
    proteins_path = os.path.join(data_dir, "proteins.csv")
    if os.path.isfile(proteins_path):
        print("  Loading proteins...")
        count = load_proteins_csv(conn, proteins_path)
        print(f"    {count} proteins loaded.")
    else:
        print(f"  WARNING: {proteins_path} not found.")

    # Load expression data
    expr_path = os.path.join(data_dir, "expression.csv")
    if os.path.isfile(expr_path):
        print("  Loading expression data...")
        count = load_expression_csv(conn, expr_path)
        print(f"    {count} expression records loaded.")
    else:
        print(f"  WARNING: {expr_path} not found.")

    print("  Database initialization complete.\n")


# ---------------------------------------------------------------------------
# CRUD Operations
# ---------------------------------------------------------------------------

def list_all_genes(conn: sqlite3.Connection) -> None:
    """Display all genes with their organism names."""
    cursor = conn.execute("""
        SELECT g.gene_id, g.gene_name, o.name AS organism, g.chromosome,
               g.start_pos, g.end_pos, g.strand
        FROM genes g
        JOIN organisms o ON g.organism_id = o.organism_id
        ORDER BY o.name, g.chromosome, g.start_pos
    """)
    rows = cursor.fetchall()

    if not rows:
        print("  No genes found in the database.")
        return

    print(f"\n  {'Gene ID':<22s} {'Name':<10s} {'Organism':<28s} {'Chr':<6s} "
          f"{'Start':>12s} {'End':>12s} {'Strand'}")
    print("  " + "-" * 100)

    for row in rows:
        print(f"  {row['gene_id']:<22s} {row['gene_name']:<10s} "
              f"{row['organism']:<28s} {row['chromosome']:<6s} "
              f"{row['start_pos']:>12,d} {row['end_pos']:>12,d} {row['strand']}")

    print(f"\n  Total: {len(rows)} genes\n")


def search_genes_by_organism(conn: sqlite3.Connection) -> None:
    """Search for genes belonging to a specific organism."""
    print("\n  Available organisms:")
    cursor = conn.execute("SELECT organism_id, name, common_name FROM organisms ORDER BY name")
    organisms = cursor.fetchall()
    for org in organisms:
        print(f"    {org['organism_id']}. {org['name']} ({org['common_name']})")

    choice = input("\n  Enter organism name or ID: ").strip()

    # Try matching by ID or name
    try:
        org_id = int(choice)
        where_clause = "o.organism_id = ?"
        param = org_id
    except ValueError:
        where_clause = "o.name LIKE ? OR o.common_name LIKE ?"
        param = f"%{choice}%"

    if "LIKE" in where_clause:
        cursor = conn.execute(f"""
            SELECT g.gene_id, g.gene_name, o.name AS organism, g.chromosome, g.description
            FROM genes g
            JOIN organisms o ON g.organism_id = o.organism_id
            WHERE {where_clause}
            ORDER BY g.gene_name
        """, (param, param))
    else:
        cursor = conn.execute(f"""
            SELECT g.gene_id, g.gene_name, o.name AS organism, g.chromosome, g.description
            FROM genes g
            JOIN organisms o ON g.organism_id = o.organism_id
            WHERE {where_clause}
            ORDER BY g.gene_name
        """, (param,))

    rows = cursor.fetchall()
    if not rows:
        print("  No genes found for that organism.")
        return

    print(f"\n  Found {len(rows)} gene(s):")
    print(f"  {'Gene ID':<22s} {'Name':<10s} {'Chr':<6s} {'Description'}")
    print("  " + "-" * 80)
    for row in rows:
        desc = (row["description"] or "")[:50]
        print(f"  {row['gene_id']:<22s} {row['gene_name']:<10s} "
              f"{row['chromosome']:<6s} {desc}")
    print()


def search_genes_by_chromosome(conn: sqlite3.Connection) -> None:
    """Search for genes on a specific chromosome."""
    chrom = input("\n  Enter chromosome (e.g., 17, X, 2L): ").strip()
    if not chrom:
        print("  No chromosome entered.")
        return

    cursor = conn.execute("""
        SELECT g.gene_id, g.gene_name, o.name AS organism, g.start_pos, g.end_pos,
               g.strand, g.description
        FROM genes g
        JOIN organisms o ON g.organism_id = o.organism_id
        WHERE g.chromosome = ?
        ORDER BY g.start_pos
    """, (chrom,))

    rows = cursor.fetchall()
    if not rows:
        print(f"  No genes found on chromosome '{chrom}'.")
        return

    print(f"\n  Genes on chromosome {chrom} ({len(rows)} found):")
    print(f"  {'Gene ID':<22s} {'Name':<10s} {'Organism':<28s} "
          f"{'Start':>12s} {'End':>12s} {'Strand'}")
    print("  " + "-" * 95)
    for row in rows:
        print(f"  {row['gene_id']:<22s} {row['gene_name']:<10s} "
              f"{row['organism']:<28s} {row['start_pos']:>12,d} "
              f"{row['end_pos']:>12,d} {row['strand']}")
    print()


def find_highly_expressed_genes(conn: sqlite3.Connection) -> None:
    """Find genes with expression above a user-specified threshold."""
    threshold_str = input("\n  Enter expression level threshold (TPM, default 1000): ").strip()
    try:
        threshold = float(threshold_str) if threshold_str else 1000.0
    except ValueError:
        print("  Invalid number. Using default threshold of 1000.")
        threshold = 1000.0

    cursor = conn.execute("""
        SELECT g.gene_name, o.name AS organism, e.tissue, e.expression_level,
               e.condition
        FROM gene_expression e
        JOIN genes g ON e.gene_id = g.gene_id
        JOIN organisms o ON g.organism_id = o.organism_id
        WHERE e.expression_level >= ?
        ORDER BY e.expression_level DESC
    """, (threshold,))

    rows = cursor.fetchall()
    if not rows:
        print(f"  No genes found with expression >= {threshold:.1f} TPM.")
        return

    print(f"\n  Genes with expression >= {threshold:.1f} TPM ({len(rows)} records):")
    print(f"  {'Gene':<10s} {'Organism':<28s} {'Tissue':<12s} "
          f"{'Level (TPM)':>12s} {'Condition'}")
    print("  " + "-" * 80)
    for row in rows:
        print(f"  {row['gene_name']:<10s} {row['organism']:<28s} "
              f"{row['tissue']:<12s} {row['expression_level']:>12.1f} "
              f"{row['condition']}")
    print()


def view_gene_details(conn: sqlite3.Connection) -> None:
    """View detailed information for a specific gene, including protein and expression."""
    gene_id = input("\n  Enter gene ID (e.g., ENSG00000141510) or gene name: ").strip()
    if not gene_id:
        print("  No gene ID entered.")
        return

    # Try matching by ID first, then by name
    cursor = conn.execute("""
        SELECT g.gene_id, g.gene_name, o.name AS organism, o.common_name,
               g.chromosome, g.start_pos, g.end_pos, g.strand, g.description
        FROM genes g
        JOIN organisms o ON g.organism_id = o.organism_id
        WHERE g.gene_id = ? OR g.gene_name LIKE ?
    """, (gene_id, f"%{gene_id}%"))

    gene = cursor.fetchone()
    if not gene:
        print(f"  Gene '{gene_id}' not found.")
        return

    gene_length = gene["end_pos"] - gene["start_pos"] + 1

    print(f"\n  {'=' * 60}")
    print(f"  GENE: {gene['gene_name']} ({gene['gene_id']})")
    print(f"  {'=' * 60}")
    print(f"  Organism:     {gene['organism']} ({gene['common_name']})")
    print(f"  Location:     Chr {gene['chromosome']}: {gene['start_pos']:,d} - {gene['end_pos']:,d} ({gene['strand']})")
    print(f"  Gene length:  {gene_length:,d} bp")
    print(f"  Description:  {gene['description']}")

    # Protein info
    cursor = conn.execute("""
        SELECT protein_id, protein_name, length, molecular_weight, function_desc
        FROM proteins
        WHERE gene_id = ?
    """, (gene["gene_id"],))

    proteins = cursor.fetchall()
    if proteins:
        print(f"\n  --- Protein Product(s) ---")
        for prot in proteins:
            print(f"  Protein ID:    {prot['protein_id']}")
            print(f"  Name:          {prot['protein_name']}")
            print(f"  Length:        {prot['length']} amino acids")
            print(f"  Mol. weight:   {prot['molecular_weight']:,.1f} Da")
            print(f"  Function:      {prot['function_desc']}")
    else:
        print(f"\n  No protein records found for this gene.")

    # Expression data
    cursor = conn.execute("""
        SELECT tissue, expression_level, condition
        FROM gene_expression
        WHERE gene_id = ?
        ORDER BY expression_level DESC
    """, (gene["gene_id"],))

    expr_rows = cursor.fetchall()
    if expr_rows:
        print(f"\n  --- Expression Data ---")
        print(f"  {'Tissue':<15s} {'Level (TPM)':>12s} {'Condition'}")
        print(f"  {'-' * 45}")
        for row in expr_rows:
            print(f"  {row['tissue']:<15s} {row['expression_level']:>12.1f} {row['condition']}")
    else:
        print(f"\n  No expression data found for this gene.")
    print()


def add_gene(conn: sqlite3.Connection) -> None:
    """Add a new gene to the database via user input."""
    print("\n  --- Add New Gene ---")

    gene_id = input("  Gene ID: ").strip()
    gene_name = input("  Gene name: ").strip()

    # Show organisms
    cursor = conn.execute("SELECT organism_id, name FROM organisms ORDER BY name")
    orgs = cursor.fetchall()
    print("  Available organisms:")
    for org in orgs:
        print(f"    {org['organism_id']}. {org['name']}")
    org_id_str = input("  Organism ID: ").strip()

    chromosome = input("  Chromosome: ").strip()
    start_str = input("  Start position: ").strip()
    end_str = input("  End position: ").strip()
    strand = input("  Strand (+/-): ").strip() or "+"
    description = input("  Description: ").strip()

    if not all([gene_id, gene_name, org_id_str, chromosome, start_str, end_str]):
        print("  ERROR: All fields except description are required.")
        return

    try:
        conn.execute(
            """INSERT INTO genes
               (gene_id, gene_name, organism_id, chromosome, start_pos, end_pos, strand, description)
               VALUES (?, ?, ?, ?, ?, ?, ?, ?)""",
            (gene_id, gene_name, int(org_id_str), chromosome,
             int(start_str), int(end_str), strand, description),
        )
        conn.commit()
        print(f"  Gene '{gene_name}' ({gene_id}) added successfully.\n")
    except sqlite3.Error as exc:
        print(f"  ERROR: Could not add gene: {exc}\n")


def update_gene(conn: sqlite3.Connection) -> None:
    """Update an existing gene's information."""
    gene_id = input("\n  Enter gene ID to update: ").strip()

    cursor = conn.execute("SELECT * FROM genes WHERE gene_id = ?", (gene_id,))
    gene = cursor.fetchone()
    if not gene:
        print(f"  Gene '{gene_id}' not found.")
        return

    print(f"  Current values for {gene_id}:")
    print(f"    Name: {gene['gene_name']}")
    print(f"    Chromosome: {gene['chromosome']}")
    print(f"    Start: {gene['start_pos']}")
    print(f"    End: {gene['end_pos']}")
    print(f"    Strand: {gene['strand']}")
    print(f"    Description: {gene['description']}")
    print("  (Press Enter to keep current value)")

    new_name = input(f"  New name [{gene['gene_name']}]: ").strip() or gene["gene_name"]
    new_chrom = input(f"  New chromosome [{gene['chromosome']}]: ").strip() or gene["chromosome"]
    new_start = input(f"  New start [{gene['start_pos']}]: ").strip()
    new_start = int(new_start) if new_start else gene["start_pos"]
    new_end = input(f"  New end [{gene['end_pos']}]: ").strip()
    new_end = int(new_end) if new_end else gene["end_pos"]
    new_strand = input(f"  New strand [{gene['strand']}]: ").strip() or gene["strand"]
    new_desc = input(f"  New description [{gene['description']}]: ").strip() or gene["description"]

    try:
        conn.execute(
            """UPDATE genes SET gene_name=?, chromosome=?, start_pos=?,
               end_pos=?, strand=?, description=? WHERE gene_id=?""",
            (new_name, new_chrom, new_start, new_end, new_strand, new_desc, gene_id),
        )
        conn.commit()
        print(f"  Gene '{gene_id}' updated successfully.\n")
    except sqlite3.Error as exc:
        print(f"  ERROR: Could not update gene: {exc}\n")


def delete_gene(conn: sqlite3.Connection) -> None:
    """Delete a gene and its related records."""
    gene_id = input("\n  Enter gene ID to delete: ").strip()

    cursor = conn.execute(
        "SELECT gene_name FROM genes WHERE gene_id = ?", (gene_id,))
    gene = cursor.fetchone()
    if not gene:
        print(f"  Gene '{gene_id}' not found.")
        return

    confirm = input(f"  Are you sure you want to delete '{gene['gene_name']}' "
                    f"({gene_id}) and all related data? (yes/no): ").strip().lower()
    if confirm != "yes":
        print("  Deletion cancelled.")
        return

    try:
        # Delete related records first (respecting foreign keys)
        conn.execute("DELETE FROM gene_expression WHERE gene_id = ?", (gene_id,))
        conn.execute("DELETE FROM proteins WHERE gene_id = ?", (gene_id,))
        conn.execute("DELETE FROM genes WHERE gene_id = ?", (gene_id,))
        conn.commit()
        print(f"  Gene '{gene_id}' and related records deleted.\n")
    except sqlite3.Error as exc:
        print(f"  ERROR: Could not delete gene: {exc}\n")


# ---------------------------------------------------------------------------
# Reports and complex queries
# ---------------------------------------------------------------------------

def summary_report(conn: sqlite3.Connection) -> str:
    """Generate a summary report of the database contents.

    Args:
        conn: Active database connection.

    Returns:
        Formatted report string.
    """
    lines: list[str] = []
    sep = "=" * 60
    sub_sep = "-" * 60

    lines.append(sep)
    lines.append("         DATABASE SUMMARY REPORT")
    lines.append(sep)
    lines.append("")

    # Counts
    gene_count = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
    protein_count = conn.execute("SELECT COUNT(*) FROM proteins").fetchone()[0]
    organism_count = conn.execute("SELECT COUNT(*) FROM organisms").fetchone()[0]
    expr_count = conn.execute("SELECT COUNT(*) FROM gene_expression").fetchone()[0]

    lines.append(f"  Total genes:                {gene_count}")
    lines.append(f"  Total proteins:             {protein_count}")
    lines.append(f"  Total organisms:            {organism_count}")
    lines.append(f"  Total expression records:   {expr_count}")
    lines.append("")

    # Genes per organism
    lines.append(sub_sep)
    lines.append("  GENES PER ORGANISM")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT o.name, o.common_name, COUNT(g.gene_id) AS gene_count
        FROM organisms o
        LEFT JOIN genes g ON o.organism_id = g.organism_id
        GROUP BY o.organism_id
        ORDER BY gene_count DESC
    """)
    for row in cursor:
        lines.append(f"  {row['name']:<30s} ({row['common_name']:<10s})  {row['gene_count']} genes")
    lines.append("")

    # Gene size statistics
    lines.append(sub_sep)
    lines.append("  GENE SIZE STATISTICS")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT g.gene_name, o.name AS organism,
               (g.end_pos - g.start_pos + 1) AS gene_length
        FROM genes g
        JOIN organisms o ON g.organism_id = o.organism_id
        ORDER BY gene_length DESC
        LIMIT 5
    """)
    lines.append("  Top 5 largest genes:")
    for row in cursor:
        lines.append(f"    {row['gene_name']:<10s} ({row['organism']:<20s})  "
                     f"{row['gene_length']:>12,d} bp")
    lines.append("")

    # Top expressed genes
    lines.append(sub_sep)
    lines.append("  TOP 10 MOST HIGHLY EXPRESSED GENES")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT g.gene_name, o.name AS organism, e.tissue,
               e.expression_level, e.condition
        FROM gene_expression e
        JOIN genes g ON e.gene_id = g.gene_id
        JOIN organisms o ON g.organism_id = o.organism_id
        ORDER BY e.expression_level DESC
        LIMIT 10
    """)
    lines.append(f"  {'Gene':<10s} {'Organism':<25s} {'Tissue':<12s} "
                 f"{'TPM':>10s} {'Condition'}")
    lines.append(f"  {'-' * 75}")
    for row in cursor:
        lines.append(f"  {row['gene_name']:<10s} {row['organism']:<25s} "
                     f"{row['tissue']:<12s} {row['expression_level']:>10.1f} "
                     f"{row['condition']}")
    lines.append("")

    # Average expression per organism
    lines.append(sub_sep)
    lines.append("  AVERAGE EXPRESSION PER ORGANISM")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT o.name AS organism,
               ROUND(AVG(e.expression_level), 1) AS avg_expr,
               ROUND(MAX(e.expression_level), 1) AS max_expr,
               COUNT(e.expression_id) AS num_records
        FROM gene_expression e
        JOIN genes g ON e.gene_id = g.gene_id
        JOIN organisms o ON g.organism_id = o.organism_id
        GROUP BY o.organism_id
        ORDER BY avg_expr DESC
    """)
    lines.append(f"  {'Organism':<30s} {'Avg TPM':>10s} {'Max TPM':>10s} {'Records':>8s}")
    lines.append(f"  {'-' * 65}")
    for row in cursor:
        lines.append(f"  {row['organism']:<30s} {row['avg_expr']:>10.1f} "
                     f"{row['max_expr']:>10.1f} {row['num_records']:>8d}")
    lines.append("")

    # Proteins with largest molecular weight
    lines.append(sub_sep)
    lines.append("  TOP 5 LARGEST PROTEINS (by molecular weight)")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT p.protein_name, p.length, p.molecular_weight,
               g.gene_name, o.name AS organism
        FROM proteins p
        JOIN genes g ON p.gene_id = g.gene_id
        JOIN organisms o ON g.organism_id = o.organism_id
        ORDER BY p.molecular_weight DESC
        LIMIT 5
    """)
    lines.append(f"  {'Protein':<35s} {'Gene':<10s} {'Length':>8s} {'MW (Da)':>12s}")
    lines.append(f"  {'-' * 70}")
    for row in cursor:
        lines.append(f"  {row['protein_name']:<35s} {row['gene_name']:<10s} "
                     f"{row['length']:>8d} {row['molecular_weight']:>12,.1f}")
    lines.append("")

    # Cancer vs Normal expression comparison
    lines.append(sub_sep)
    lines.append("  CANCER vs NORMAL EXPRESSION COMPARISON")
    lines.append(sub_sep)
    cursor = conn.execute("""
        SELECT g.gene_name,
               e_normal.tissue,
               e_normal.expression_level AS normal_level,
               e_cancer.expression_level AS cancer_level,
               ROUND(e_cancer.expression_level / e_normal.expression_level, 2) AS fold_change
        FROM gene_expression e_normal
        JOIN gene_expression e_cancer
          ON e_normal.gene_id = e_cancer.gene_id
          AND e_normal.tissue = e_cancer.tissue
          AND e_normal.condition = 'Normal'
          AND e_cancer.condition = 'Cancer'
        JOIN genes g ON e_normal.gene_id = g.gene_id
        ORDER BY fold_change DESC
    """)
    rows = cursor.fetchall()
    if rows:
        lines.append(f"  {'Gene':<10s} {'Tissue':<12s} {'Normal TPM':>12s} "
                     f"{'Cancer TPM':>12s} {'Fold Change':>12s}")
        lines.append(f"  {'-' * 65}")
        for row in rows:
            lines.append(f"  {row['gene_name']:<10s} {row['tissue']:<12s} "
                         f"{row['normal_level']:>12.1f} {row['cancer_level']:>12.1f} "
                         f"{row['fold_change']:>12.2f}x")
    lines.append("")

    lines.append(sep)
    lines.append("  END OF REPORT")
    lines.append(sep)

    return "\n".join(lines)


def run_custom_query(conn: sqlite3.Connection) -> None:
    """Allow the user to run a custom SQL query."""
    print("\n  Enter a SQL query (SELECT only for safety):")
    query = input("  SQL> ").strip()

    if not query:
        print("  No query entered.")
        return

    # Safety check: only allow SELECT statements
    if not query.upper().startswith("SELECT"):
        print("  ERROR: Only SELECT queries are allowed in this mode.")
        return

    try:
        cursor = conn.execute(query)
        rows = cursor.fetchall()

        if not rows:
            print("  Query returned no results.")
            return

        # Print column headers
        columns = [desc[0] for desc in cursor.description]
        header = "  " + "  ".join(f"{col:<20s}" for col in columns)
        print(header)
        print("  " + "-" * len(header))

        for row in rows:
            values = "  ".join(f"{str(val):<20s}" for val in row)
            print(f"  {values}")

        print(f"\n  {len(rows)} row(s) returned.\n")

    except sqlite3.Error as exc:
        print(f"  SQL Error: {exc}\n")


# ---------------------------------------------------------------------------
# Interactive menu
# ---------------------------------------------------------------------------

def interactive_menu(conn: sqlite3.Connection) -> None:
    """Run the interactive menu-driven interface.

    Args:
        conn: Active database connection.
    """
    sep = "=" * 60

    while True:
        print(sep)
        print("       GENE DATABASE MANAGEMENT SYSTEM")
        print(sep)
        print()
        print("  1.  Initialize database (create tables + load data)")
        print("  2.  View all genes")
        print("  3.  Search genes by organism")
        print("  4.  Search genes by chromosome")
        print("  5.  Find highly expressed genes")
        print("  6.  View gene details (with protein and expression)")
        print("  7.  Add a new gene")
        print("  8.  Update gene information")
        print("  9.  Delete a gene")
        print("  10. Summary report")
        print("  11. Custom SQL query")
        print("  0.  Exit")
        print()

        choice = input("  Enter choice: ").strip()

        if choice == "1":
            initialize_database(conn)
        elif choice == "2":
            list_all_genes(conn)
        elif choice == "3":
            search_genes_by_organism(conn)
        elif choice == "4":
            search_genes_by_chromosome(conn)
        elif choice == "5":
            find_highly_expressed_genes(conn)
        elif choice == "6":
            view_gene_details(conn)
        elif choice == "7":
            add_gene(conn)
        elif choice == "8":
            update_gene(conn)
        elif choice == "9":
            delete_gene(conn)
        elif choice == "10":
            report = summary_report(conn)
            print(report)
        elif choice == "11":
            run_custom_query(conn)
        elif choice == "0":
            print("  Goodbye!")
            break
        else:
            print("  Invalid choice. Please try again.\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="Gene Database Management System with SQLite."
    )
    parser.add_argument(
        "--db",
        default=get_db_path(),
        help="Path to SQLite database file (default: output/gene_database.db)",
    )
    parser.add_argument(
        "--init",
        action="store_true",
        help="Initialize the database (create tables and load sample data)",
    )
    parser.add_argument(
        "--report",
        action="store_true",
        help="Print the summary report and exit",
    )

    args = parser.parse_args()

    conn = connect_db(args.db)
    print(f"  Database: {args.db}")

    try:
        if args.init:
            initialize_database(conn)

        if args.report:
            # Ensure tables exist before reporting
            create_tables(conn)
            report = summary_report(conn)
            print(report)

            if not args.init:
                # Non-interactive mode, just report
                return

        if not args.init and not args.report:
            # Interactive mode
            interactive_menu(conn)

    finally:
        conn.close()


if __name__ == "__main__":
    main()
