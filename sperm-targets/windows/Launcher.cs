// Optional Windows wrapper for the same offline HTML used on macOS and Linux.
// Compatible with the .NET Framework C# compiler. No server or installer.
using System;
using System.Diagnostics;
using System.IO;
using System.Reflection;
using System.Security.Cryptography;
using System.Windows.Forms;

internal static class Launcher
{
    private static string Digest(Stream stream)
    {
        using (var sha = SHA256.Create())
        {
            return BitConverter.ToString(sha.ComputeHash(stream)).Replace("-", "");
        }
    }

    private static string ExtractPage()
    {
        var root = Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData);
        if (String.IsNullOrWhiteSpace(root))
            throw new IOException("The local application data folder is unavailable.");

        using (var page = Assembly.GetExecutingAssembly().GetManifestResourceStream("App.html"))
        {
            if (page == null || page.Length == 0)
                throw new InvalidDataException("Missing embedded HTML.");

            var hash = Digest(page);
            var folder = Path.Combine(root, "SpermGenomics", hash);
            Directory.CreateDirectory(folder);
            var destination = Path.Combine(folder, "index.html");

            if (!File.Exists(destination))
            {
                var staged = Path.Combine(folder, Path.GetRandomFileName());
                try
                {
                    page.Position = 0;
                    using (var output = new FileStream(staged, FileMode.CreateNew, FileAccess.Write))
                        page.CopyTo(output);

                    try { File.Move(staged, destination); }
                    catch (IOException) { if (!File.Exists(destination)) throw; }
                }
                finally
                {
                    if (File.Exists(staged)) File.Delete(staged);
                }
            }

            using (var saved = File.OpenRead(destination))
            {
                if (Digest(saved) != hash)
                    throw new InvalidDataException("The local copy has changed. Open the supplied HTML directly.");
            }
            return destination;
        }
    }

    [STAThread]
    private static int Main(string[] args)
    {
        bool check = args.Length == 1 && args[0] == "--check";
        if (args.Length != 0 && !check) return 2;
        try
        {
            string destination = ExtractPage();
            if (!check)
                Process.Start(new ProcessStartInfo { FileName = destination, UseShellExecute = true });
            return 0;
        }
        catch (Exception error)
        {
            if (!check)
                MessageBox.Show(error.Message, "Sperm genomics", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 1;
        }
    }
}
