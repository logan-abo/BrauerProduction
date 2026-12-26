# Run from the repository root in GAP. Any ordinary or Brauer table works.
#
# Read("src/Utils/prime_order_table.g");
# Read("tables/14/2A14/2A14_mod11.g");
# ExportPrimeOrderTable("2A14_mod11_prime.txt", mod11, "gap");
# ExportPrimeOrderTable("2A14_mod11_prime.csv", mod11, "csv");
#
# The GAP text includes the placeholder legend. The CSV contains just the
# class headings and character rows. Import as text to preserve symbols
# such as -A, /A and *A in spreadsheets that interpret formulas.

Read("src/Utils/Export.g");

ExportPrimeOrderTable := function(filename, tbl, format)
    local orders, classes, out, irr, names, display, data, columns, i, row;

    if not format in ["gap", "csv"] then
        Error("format must be \"gap\" or \"csv\"");
    fi;

    orders := OrdersClassRepresentatives(tbl);
    classes := Filtered([1 .. Length(orders)], j -> IsPrimeInt(orders[j]));
    if IsEmpty(classes) then
        Error("the table has no prime-order classes");
    fi;

    out := OutputTextFile(filename, false);
    if out = fail then
        Error("could not open output file: ", filename);
    fi;
    SetPrintFormattingStatus(out, false);

    if format = "gap" then
        CALL_WITH_STREAM(out, Display, [tbl, rec(classes := classes)]);
    else
        irr := Irr(tbl);
        if HasCharacterNames(tbl) then
            names := CharacterNames(tbl);
        else
            names := List([1 .. Length(irr)], i -> Concatenation("X.", String(i)));
        fi;

        # Display assigns letters down each selected column in turn.
        # Share its formatter state across columns, then write by row.
        display := CharacterTableDisplayDefaults.Global;
        data := display.StringEntryData(tbl);
        columns := List(classes, j ->
            List(irr, chi -> display.StringEntry(chi[j], data)));

        row := Concatenation(["Character"], ClassNames(tbl){classes});
        AppendTo(out, CSVLine(List(row, CSVQuote)), "\n");
        for i in [1 .. Length(irr)] do
            row := Concatenation([names[i]], List(columns, col -> col[i]));
            AppendTo(out, CSVLine(List(row, CSVQuote)), "\n");
        od;
    fi;

    CloseStream(out);
end;
