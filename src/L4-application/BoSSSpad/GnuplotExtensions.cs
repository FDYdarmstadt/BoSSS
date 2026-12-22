/* =======================================================================
Copyright 2017 Technische Universitaet Darmstadt, Fachgebiet fuer Stroemungsdynamik (chair of fluid dynamics)

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
*/

using ilPSP;
using BoSSS.Application.FileBasedApps;
using BoSSS.Platform;
using BoSSS.Solution.Gnuplot;
using System.Drawing;
using System.IO;
using System;
using System.Diagnostics;
using System.Linq;
//using Microsoft.AspNetCore.Html;

namespace BoSSS.Application.BoSSSpad {


    /// <summary>
    /// Spice up <see cref="Plot2Ddata"/>
    /// </summary>
    public static class GnuplotExtensions {
        
        /*
        /// <summary>
        /// Plot to a gif file (`set terminal png`).
        /// </summary>
        /// <param name="gp"></param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        static public Image PlotGIF(this Gnuplot gp, int xRes = 800, int yRes = 600) {

          
            // set output file
            string OutfileName = Path.GetTempFileName();
            
            try {
                gp.SaveToGIF(OutfileName, xRes, yRes);
            } catch (IOException ioe) {
                Console.Error.WriteLine($"Gnuplot wrapper has thrown {ioe.GetType().Name}: {ioe.Message}");
            }


            // return image
            var fi = (new FileInfo(OutfileName));
            if (fi.Exists && fi.Length > 0) {
                byte[] IOMmem = File.ReadAllBytes(OutfileName);
                File.Delete(OutfileName);
                return Image.FromStream(new MemoryStream(IOMmem));
                //return Image.FromFile(OutfileName); // it seems, the image object does not work anymore when the file is deleted
            } else {
                Console.Error.WriteLine("Gnuplot output file empty or non-existent.");
                return null;
            }
        }//*/
        
        /// <summary>
        /// Plot to a scalable vector graphics file (`set terminal svg`).
        /// </summary>
        /// <param name="gp"></param>
        /// <param name="xRes">Horizontal resolution in pixels.</param>
        /// <param name="yRes">Vertical resolution in pixels.</param>
        static public Microsoft.AspNetCore.Html.HtmlString PlotSVG(this Gnuplot gp, int xRes = 800, int yRes = 600) {
            string OutfileName = Path.GetTempFileName();

            Console.WriteLine("Note: In a Jupyter Worksheet, you must NOT have a trailing semicolon in order to see the plot on screen; otherwise, the output migth be surpressed.!");

            try {
                gp.SaveToSVG(OutfileName, xRes, yRes);
            } catch (IOException ioe) {
                Console.Error.WriteLine($"Gnuplot wrapper has thrown {ioe.GetType().Name}: {ioe.Message}");
            }

            // return image
            var fi = (new FileInfo(OutfileName));
            if (fi.Exists && fi.Length > 0) {
                string SVGtext = File.ReadAllText(OutfileName);
                File.Delete(OutfileName);
                var svg = new Microsoft.AspNetCore.Html.HtmlString(SVGtext);
                if (HtmlOutput.IsActive)
                    HtmlOutput.WriteHtmlValue(svg, fromPlotNow: true);
                return svg;
                //return Image.FromFile(OutfileName); // it seems, the image object does not work anymore when the file is deleted
            } else {
                Console.Error.WriteLine("Gnuplot output file empty or non-existent.");
                return null;
            }
        }
    }
}
