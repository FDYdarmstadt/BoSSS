#nullable enable

using System;
using System.Collections;
using System.Collections.Generic;
using System.Data;
using System.Globalization;
using System.Linq;
using System.Net;
using System.Reflection;
using System.Text;

namespace BoSSS.Application.FileBasedApps {
    /// <summary>Renders values as escaped HTML for reports and notebooks.</summary>
    internal static class DisplayRenderer {
        const int MaxRows = 100;

        internal static string Render(object? value) {
            if (value == null || IsScalar(value.GetType()))
                return "<div class=\"display-value\">" + Encode(value) + "</div>";
            if (value is DataTable table)
                return RenderTable(table.Columns.Cast<DataColumn>().Select(c => c.ColumnName).ToArray(),
                    table.Rows.Cast<DataRow>().Select(row => table.Columns.Cast<DataColumn>().Select(c => row[c]).ToArray()));
            if (value is Array matrix && matrix.Rank == 2) {
                var columns = Enumerable.Range(0, matrix.GetLength(1)).Select(i => i.ToString(CultureInfo.InvariantCulture)).ToArray();
                return RenderTable(columns, MatrixRows(matrix));
            }
            if (value is IDictionary dictionary)
                return RenderTable(new[] { "Key", "Value" }, DictionaryRows(dictionary));
            if (value is IEnumerable sequence) {
                var rows = new List<object?>();
                foreach (object? item in sequence) {
                    rows.Add(item);
                    if (rows.Count > MaxRows) break;
                }
                var first = rows.FirstOrDefault(item => item != null);
                if (first == null || IsScalar(first.GetType()))
                    return RenderInlineSequence(rows);
                var properties = first == null ? Array.Empty<PropertyInfo>() : Properties(first.GetType());
                if (properties.Length == 0)
                    return RenderTable(new[] { "Value" }, rows.Select(item => new[] { item }));
                return RenderTable(properties.Select(p => p.Name).ToArray(), rows.Select(item => PropertyValues(item, properties)));
            }
            var objectProperties = Properties(value.GetType());
            return objectProperties.Length == 0
                ? "<div class=\"display-value\">" + Encode(value) + "</div>"
                : RenderTable(new[] { "Property", "Value" }, objectProperties.Select(p => new[] { p.Name, p.GetValue(value) }));
        }

        static string RenderInlineSequence(List<object?> values) {
            var html = new StringBuilder("<div class=\"display-array\">[ ");
            int count = Math.Min(values.Count, MaxRows);
            for (int i = 0; i < count; i++) {
                if (i > 0) html.Append(", ");
                html.Append(Encode(values[i]));
            }
            if (values.Count > MaxRows) html.Append(", …");
            return html.Append(" ]</div>").ToString();
        }

        static IEnumerable<object?[]> MatrixRows(Array matrix) {
            for (int i = matrix.GetLowerBound(0); i <= matrix.GetUpperBound(0); i++) {
                var row = new object?[matrix.GetLength(1)];
                for (int j = 0; j < row.Length; j++) row[j] = matrix.GetValue(i, j + matrix.GetLowerBound(1));
                yield return row;
            }
        }

        static IEnumerable<object?[]> DictionaryRows(IDictionary dictionary) {
            foreach (DictionaryEntry entry in dictionary) yield return new[] { entry.Key, entry.Value };
        }

        static PropertyInfo[] Properties(Type type) => IsScalar(type) ? Array.Empty<PropertyInfo>() :
            type.GetProperties(BindingFlags.Instance | BindingFlags.Public)
                .Where(p => p.CanRead && p.GetMethod?.IsPublic == true && p.GetIndexParameters().Length == 0).ToArray();

        static object?[] PropertyValues(object? value, PropertyInfo[] properties) =>
            properties.Select(p => value != null && p.DeclaringType!.IsInstanceOfType(value) ? p.GetValue(value) : null).ToArray();

        static bool IsScalar(Type type) => type.IsPrimitive || type.IsEnum || type == typeof(string) ||
            type == typeof(decimal) || type == typeof(DateTime) || type == typeof(DateTimeOffset) ||
            type == typeof(TimeSpan) || type == typeof(Guid);

        static string Encode(object? value) => WebUtility.HtmlEncode(value == null || value == DBNull.Value ? "null" :
            (value is IFormattable formattable ? formattable.ToString(null, CultureInfo.InvariantCulture) : value.ToString()) ?? "");

        static string RenderTable(string[] columns, IEnumerable<object?[]> rows) {
            var html = new StringBuilder("<div class=\"display-table\"><table><thead><tr>");
            foreach (string column in columns) html.Append("<th>").Append(Encode(column)).Append("</th>");
            html.Append("</tr></thead><tbody>");
            int count = 0;
            foreach (var row in rows) {
                if (count++ == MaxRows) break;
                html.Append("<tr>");
                foreach (object? cell in row) html.Append("<td>").Append(Encode(cell)).Append("</td>");
                html.Append("</tr>");
            }
            html.Append("</tbody></table>");
            if (count > MaxRows) html.Append("<p>Showing first 100 rows.</p>");
            return html.Append("</div>").ToString();
        }
    }
}
