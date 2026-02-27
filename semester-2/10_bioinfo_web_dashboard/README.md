# Project 10: Bioinformatics Web Dashboard

## Problem Statement

Bioinformatics tools are often command-line programs that can be difficult for
non-technical users to access. Building a web interface makes these tools accessible
through a browser, enabling researchers to analyze sequences without writing code.

This project creates a Flask web application that provides three bioinformatics tools:
DNA analysis, protein analysis, and pairwise sequence alignment (Needleman-Wunsch).

## Key Concepts

### Web Applications
A web application runs on a server and is accessed through a web browser. The server
processes requests and returns HTML pages. The request-response cycle:

1. User submits a form (HTTP POST request)
2. Server receives the data and runs analysis
3. Server renders an HTML template with results
4. Browser displays the result page

### Flask
Flask is a lightweight Python web framework. Key components:
- **Routes**: URL paths mapped to Python functions (`@app.route("/path")`)
- **Templates**: HTML files with Jinja2 placeholders (`{{ variable }}`)
- **Request handling**: Access form data via `request.form`
- **Template rendering**: `render_template("file.html", data=value)`

### HTML Forms
HTML forms collect user input and send it to the server:
- `<form method="POST">` sends data via HTTP POST
- `<textarea>` for multi-line input (sequences)
- `<input type="submit">` to submit the form

### REST Concepts
REST (Representational State Transfer) is an architectural style for web APIs:
- **Resources**: URLs represent resources (e.g., `/dna-analysis`)
- **HTTP Methods**: GET (retrieve), POST (submit data), PUT (update), DELETE (remove)
- **Stateless**: Each request contains all information needed to process it

### DNA Analysis Concepts
- **Nucleotide counts**: Count of A, T, G, C bases
- **GC content**: Percentage of G and C bases (indicator of thermal stability)
- **Reverse complement**: The complementary strand read in reverse (A<->T, G<->C)
- **Transcription**: DNA -> mRNA (T replaced by U)

### Protein Analysis Concepts
- **Amino acid composition**: Frequency of each amino acid in the sequence
- **Molecular weight**: Sum of residue weights + water molecule (18.015 Da)
- **Amino acid categories**: Polar, nonpolar, charged, aromatic, etc.

### Needleman-Wunsch Algorithm
A dynamic programming algorithm for global pairwise sequence alignment:
1. Build a scoring matrix with match/mismatch/gap penalties
2. Fill the matrix using recurrence relation
3. Traceback from bottom-right to top-left to find the optimal alignment
4. Report the alignment score and aligned sequences

## Solution Approach

1. **Build** a Flask application with multiple routes.
2. **Implement** DNA analysis functions (composition, GC, reverse complement).
3. **Implement** protein analysis functions (composition, molecular weight).
4. **Implement** Needleman-Wunsch global alignment algorithm.
5. **Create** HTML templates with forms for input and result display.
6. **Use** basic inline CSS for clean, functional styling.

## Files

```
10_bioinfo_web_dashboard/
├── README.md
├── src/
│   └── app.py                        # Flask application with all routes and logic
├── templates/
│   ├── base.html                     # Base template with navigation
│   ├── index.html                    # Home page
│   ├── dna_analysis.html             # DNA analysis form + results
│   ├── protein_analysis.html         # Protein analysis form + results
│   └── alignment.html                # Alignment form + results
├── data/                             # (not used, included for consistency)
└── output/                           # (not used, included for consistency)
```

## How to Run

### Step 1 — Install Flask (the only external library needed across all 10 projects):

| Windows (Command Prompt) | Linux / Mac (Terminal) |
|--------------------------|------------------------|
| `pip install flask` | `pip3 install flask` |

Only needs to be done once.

### Step 2 — Start the application:

From inside the `semester-2/` folder:

| Windows | Linux / Mac |
|---------|-------------|
| `cd 10_bioinfo_web_dashboard` | `cd 10_bioinfo_web_dashboard` |
| `python src\app.py` | `python3 src/app.py` |

### Step 3 — Open in browser:

```
http://127.0.0.1:5000
```

Leave the terminal open while using the app. Press `Ctrl+C` to stop the server.

## Expected Output

### Home Page (http://127.0.0.1:5000)
A welcome page with navigation links to each tool.

### DNA Analysis (http://127.0.0.1:5000/dna)
- Input: DNA sequence in a text box
- Output:
  - Sequence length
  - Nucleotide counts (A, T, G, C)
  - GC content percentage
  - Reverse complement
  - RNA transcript

### Protein Analysis (http://127.0.0.1:5000/protein)
- Input: Protein sequence in a text box
- Output:
  - Sequence length
  - Molecular weight
  - Amino acid composition table
  - Category breakdown (polar, nonpolar, etc.)

### Sequence Alignment (http://127.0.0.1:5000/alignment)
- Input: Two sequences in separate text boxes
- Output:
  - Aligned sequences with match/mismatch indicators
  - Alignment score
  - Alignment statistics (matches, mismatches, gaps)

## Skills Demonstrated

- Flask web application development
- HTML form handling (GET/POST)
- Jinja2 template rendering with template inheritance
- Inline CSS for web page styling
- DNA/RNA sequence analysis algorithms
- Protein biochemistry calculations
- Needleman-Wunsch dynamic programming alignment
- Input validation and error handling
- MVC-like separation (routes, logic, templates)
