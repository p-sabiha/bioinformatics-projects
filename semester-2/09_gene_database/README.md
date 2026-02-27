# Project 9: Gene Database

## Problem Statement

Biological research generates vast amounts of data about genes, their protein products,
and expression levels across tissues and conditions. Organizing this data in a relational
database allows efficient querying, cross-referencing, and analysis. SQLite provides an
excellent lightweight database engine for bioinformatics applications.

This project builds a gene database with SQLite, implementing proper relational design,
CRUD operations, complex queries with JOINs, and an interactive command-line interface.

## Key Concepts

### Relational Databases
A relational database organizes data into tables (relations) with rows (records) and
columns (attributes). Tables are linked through primary keys and foreign keys, enabling
efficient storage and retrieval of related data.

### Entity-Relationship (ER) Diagram

```
┌─────────────┐       ┌──────────────┐       ┌──────────────────┐
│  organisms  │       │    genes     │       │    proteins      │
├─────────────┤       ├──────────────┤       ├──────────────────┤
│ organism_id │◄──────│ organism_id  │       │ protein_id       │
│ name        │  FK   │ gene_id (PK) │◄──────│ gene_id (FK)     │
│ taxonomy_id │       │ gene_name    │       │ protein_name     │
│ common_name │       │ chromosome   │       │ length           │
└─────────────┘       │ start_pos    │       │ molecular_weight │
                      │ end_pos      │       │ function_desc    │
                      │ strand       │       └──────────────────┘
                      │ description  │
                      └──────┬───────┘
                             │
                             │ FK
                      ┌──────┴───────────┐
                      │ gene_expression  │
                      ├──────────────────┤
                      │ expression_id    │
                      │ gene_id (FK)     │
                      │ tissue           │
                      │ expression_level │
                      │ condition        │
                      └──────────────────┘
```

### SQL (Structured Query Language)
SQL is the standard language for interacting with relational databases:
- **DDL** (Data Definition Language): CREATE, ALTER, DROP tables
- **DML** (Data Manipulation Language): INSERT, SELECT, UPDATE, DELETE
- **JOINs**: Combine rows from two or more tables based on related columns
- **Aggregations**: COUNT, SUM, AVG, MIN, MAX with GROUP BY

### Database Normalization
Normalization organizes tables to reduce redundancy:
- **1NF**: Each column contains atomic values; no repeating groups
- **2NF**: All non-key columns depend on the entire primary key
- **3NF**: No transitive dependencies (non-key depends only on the key)

This database uses 3NF: organisms, genes, proteins, and expression data are in
separate tables, linked by foreign keys.

### CRUD Operations
The four basic operations for persistent storage:
- **Create**: INSERT new records
- **Read**: SELECT and query records
- **Update**: UPDATE existing records
- **Delete**: DELETE records

### SQLite
A self-contained, serverless relational database engine. The entire database is stored
in a single file. SQLite is included in Python's standard library (sqlite3 module),
requiring no external dependencies.

## Solution Approach

1. **Design** a normalized database schema with 4 tables and proper foreign keys.
2. **Create** the database and tables using SQLite DDL.
3. **Load** sample data from CSV files into the database.
4. **Implement** CRUD operations for each table.
5. **Write** complex queries using JOINs and aggregations.
6. **Generate** summary reports from query results.
7. **Provide** an interactive menu-driven interface.

## Files

```
09_gene_database/
├── README.md
├── src/
│   └── gene_db.py           # Main script with database operations
├── data/
│   ├── genes.csv            # Sample gene data
│   ├── proteins.csv         # Sample protein data linked to genes
│   └── expression.csv       # Sample expression data
└── output/                  # Directory for database file and reports
```

## How to Run

From inside the `semester-2/` folder:

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `cd 09_gene_database` | `cd 09_gene_database` |
| `python src\gene_db.py` | `python3 src/gene_db.py` |

This launches an interactive menu. You can also run in non-interactive mode:

```
# Initialize database and load data, then print summary report
python src/gene_db.py --init --report

# Just print the report from existing database
python src/gene_db.py --report
```

## Expected Output

### Interactive Menu:
```
============================================================
         GENE DATABASE MANAGEMENT SYSTEM
============================================================

Database: output/gene_database.db

  1. Initialize database (create tables + load data)
  2. View all genes
  3. Search genes by organism
  4. Search genes by chromosome
  5. Find highly expressed genes
  6. View gene details (with protein and expression)
  7. Add a new gene
  8. Update gene information
  9. Delete a gene
  10. Summary report
  11. Custom SQL query
  0. Exit

Enter choice:
```

### Summary Report:
```
--- SUMMARY REPORT ---
Total genes:       20
Total proteins:    18
Total organisms:   4
Total expression records: 45

Genes per organism:
  Homo sapiens:       8
  Mus musculus:       5
  Drosophila melanogaster: 4
  Arabidopsis thaliana: 3

Top 5 most highly expressed genes:
  GAPDH   (Homo sapiens)      Liver     2450.5 TPM
  ACTB    (Homo sapiens)      Heart     2120.3 TPM
  ...
```

## Skills Demonstrated

- SQLite database design and creation
- SQL DDL (CREATE TABLE with constraints)
- SQL DML (INSERT, SELECT, UPDATE, DELETE)
- JOIN queries across multiple tables
- Aggregate functions (COUNT, AVG, MAX) with GROUP BY
- CSV file parsing and data loading
- Interactive command-line interface
- Error handling and input validation
- Database normalization (3NF)
- Foreign key constraints
