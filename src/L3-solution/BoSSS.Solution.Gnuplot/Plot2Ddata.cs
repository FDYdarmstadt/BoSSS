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

using System;
using System.Collections.Generic;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Text;
using Newtonsoft.Json;
using BoSSS.Platform;
using BoSSS.Solution.Gnuplot;
using ilPSP;
using System.Runtime.Serialization;
using ilPSP.Utils;

namespace BoSSS.Solution.Gnuplot {

    /// <summary>
    /// The high-level Gnuplot interface; contains 
    /// - sets of abscissas with the corresponding sets of values (<see cref="dataGroups"/>)
    /// - plot formatting options
    /// After all data values are set, transformed to a <see cref="Gnuplot"/> object ('low-level Gnuplot')
    /// by <see cref="GnuplotExtensions.ToGnuplot(Plot2Ddata, GnuplotPageLayout)"/>.
    /// </summary>
    [Serializable]
    [DataContract]
    public class Plot2Ddata {

        /// <summary>
        /// Represents a single set of abscissas with the corresponding set of values.
        /// </summary>
        [Serializable]
        [DataContract]
        public class XYvalues : ICloneable {

            /// <summary>
            /// Gnuplot Style to use.
            /// </summary>
            public BoSSS.Solution.Gnuplot.PlotFormat Format = new PlotFormat() {
                PointType = PointTypes.Circle,
                DashType = DashTypes.Solid,
                LineColor = LineColors.Black,
                LineWidth = 1,
                PointSize = 0.7,
                Style = Styles.LinesPoints
            };


            /// <summary>
            /// The name of the group, i.e. the name which may show up in the legend.
            /// </summary>
            [DataMember]
            public string Name;

            /// <summary>
            /// Use secondary X axis (can have another range as primary one).
            /// </summary>
            [DataMember]
            public bool UseX2 = false;

            /// <summary>
            /// Use secondary Y axis (can have another range as primary one).
            /// </summary>
            [DataMember]
            public bool UseY2 = false;

            /// <summary>
            /// The points of evaluation, i.e. x-values
            /// </summary>
            [DataMember]
            public double[] Abscissas;

            /// <summary>
            /// The values at the <see cref="Abscissas"/>, i.e. y-values
            /// </summary>
            [DataMember]
            public double[] Values;

            /// <summary>
            /// Constructs a data group.
            /// </summary>
            /// <param name="name">
            /// The name of the group
            /// </param>
            /// <param name="abscissas">
            /// The points of evaluation, i.e. x-values
            /// </param>
            /// <param name="values">
            /// The values at the <see cref="Abscissas"/>, i.e. y-values. Note
            /// that the length must be equal to the length of
            /// <paramref name="abscissas"/>.
            /// </param>
            public XYvalues(string name, IEnumerable<double> abscissas, IEnumerable<double> values) {
                double[] _abscissas = abscissas.ToArray().CloneAs();
                double[] _values = values.ToArray().CloneAs();
                
                if (_abscissas.Length != _values.Length) {
                    throw new ArgumentException(
                        "Number of x and y values must be identical within each group");
                }

                this.Name = name;
                this.Abscissas = _abscissas;
                this.Values = _values;
            }

            /// <summary>
            /// Constructs a data group.
            /// </summary>
            /// <param name="name">
            /// The name of the group
            /// </param>
            public XYvalues(string name) {

                this.Name = name;
                this.Abscissas = new double[0];
                this.Values = new double[0];
            }

            /// <summary>
            /// Empty constructor for deserialization only.
            /// </summary>
            private XYvalues() {

                this.Name = null;
                this.Abscissas = new double[0];
                this.Values = new double[0];
            }

            #region ICloneable Members

            /// <summary>
            /// Clone
            /// </summary>
            public object Clone() {
                return new XYvalues(
                    this.Name.CloneAs(),
                    this.Abscissas.CloneAs(),
                    this.Values.CloneAs()) {
                    Format = this.Format.CloneAs()
                };
            }

            #endregion
        }

        /// <summary>
        /// For each group: A set of data consisting of the x- and the
        /// y-values.
        /// </summary>
        /// <remarks>
        /// The logarithm is not applied to this data, even if
        /// <see cref="LogX"/> or <see cref="LogY"/> is true.
        /// This will be done on the fly during
        /// the post-processing of the data
        /// </remarks>
        [DataMember]
        public XYvalues[] dataGroups;

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(XYvalues dataGroup, string FormatString = null) {
            var fmt = FormatString != null ? new PlotFormat(FormatString) : null;
            return AddDataGroup(dataGroup, fmt);
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(string name, IEnumerable<double> Abscissas, IEnumerable<double> values, string FormatString = null) {
            var fmt = FormatString != null ? new PlotFormat(FormatString) : null;
            return AddDataGroup(name, Abscissas, values, fmt);
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(string name, IEnumerable<double> Abscissas, IEnumerable<double> values){
            return AddDataGroup(name, Abscissas, values, default(string));
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(IEnumerable<double> Abscissas, IEnumerable<double> values, string FormatString = null) {
            var fmt = FormatString != null ? new PlotFormat(FormatString) : null;
            return AddDataGroup(Abscissas, values, fmt);
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(XYvalues dataGroup, PlotFormat Format = null) {
            dataGroup.AddToArray(ref dataGroups);
            if(Format != null) {
                dataGroups[dataGroups.Length - 1].Format = Format;
            }
            return dataGroup;
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(XYvalues dataGroup) {
            dataGroup.AddToArray(ref dataGroups);
            return dataGroup;
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(string name, IEnumerable<double> Abscissas, IEnumerable<double> values, PlotFormat Format = null) {
            var r = new XYvalues(name, Abscissas.ToArray(), values.ToArray());
            return AddDataGroup(r, Format);
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(IEnumerable<double> Abscissas, IEnumerable<double> values, PlotFormat Format = null) {
            var r = new XYvalues(null, Abscissas.ToArray(), values.ToArray());
            return AddDataGroup(r, Format);
        }

        /// <summary>
        /// Adds a new <see cref="XYvalues"/> objects to <see cref="dataGroups"/>.
        /// </summary>
        public XYvalues AddDataGroup(IEnumerable<double> Abscissas, IEnumerable<double> values) {
            var r = new XYvalues(null, Abscissas.ToArray(), values.ToArray());
            return AddDataGroup(r, default(string));
        }
        
        /// <summary>
        /// Indicates whether the abscissas should be scaled logarithmically.
        /// </summary>
        [DataMember]
        public bool LogX;

        /// <summary>
        /// Indicates whether the values should be scaled logarithmically.
        /// </summary>
        [DataMember]
        public bool LogY;

        /// <summary>
        /// Logarithmic base of x-axis.
        /// </summary>
        [DataMember]
        public int LogBaseX = 10;

        /// <summary>
        /// Logarithmic base of y-axis.
        /// </summary>
        [DataMember]
        public int LogBaseY = 10;


        /// <summary>
        /// Indicates whether the secondary abscissas should be scaled logarithmically.
        /// </summary>
        [DataMember]
        public bool LogX2;

        /// <summary>
        /// Indicates whether the secondary values axis  should be scaled logarithmically.
        /// </summary>
        [DataMember]
        public bool LogY2;

        /// <summary>
        /// x-range minimum, optional 
        /// </summary>
        [DataMember]
        public double? XrangeMin = null;

        /// <summary>
        /// x-range maximum, optional 
        /// </summary>
        [DataMember]
        public double? XrangeMax = null;

        /// <summary>
        /// y-range minimum, optional 
        /// </summary>
        [DataMember]
        public double? YrangeMin = null;

        /// <summary>
        /// y-range maximum, optional 
        /// </summary>
        [DataMember]
        public double? YrangeMax = null;

        /// <summary>
        /// y-range (secondary axis) minimum, optional 
        /// </summary>
        [DataMember]
        public double? Y2rangeMin = null;

        /// <summary>
        /// y-range (secondary axis) maximum, optional 
        /// </summary>
        [DataMember]
        public double? Y2rangeMax = null;

        /// <summary>
        /// x-range (secondary axis) minimum, optional 
        /// </summary>
        [DataMember]
        public double? X2rangeMin = null;

        /// <summary>
        /// x-range (secondary axis) maximum, optional 
        /// </summary>
        [DataMember]
        public double? X2rangeMax = null;

        /// <summary>
        /// Label for X-axis
        /// </summary>
        [DataMember]
        public string Xlabel = null;

        /// <summary>
        /// Label for secondary X-Axis
        /// </summary>
        [DataMember]
        public string X2label = null;

        /// <summary>
        /// Label for Y-Axis
        /// </summary>
        [DataMember]
        public string Ylabel = null;

        /// <summary>
        /// Label for secondary Y-Axis
        /// </summary>
        [DataMember]
        public string Y2label = null;

        /// <summary>
        /// Se title of the plot.
        /// </summary>
        [DataMember]
        public string Title = null;

        /// <summary>
        /// Set font of title of the plot.
        /// </summary>
        [DataMember]
        public double TitleFont = 0.0;

        /// <summary>
        /// Fontsize for the Labels.
        /// </summary>
        [DataMember]
        public double LabelFont = 16.0;

        /// <summary>
        /// Fontsize for the Labels title.
        /// </summary>
        [DataMember]
        public double LabelTitleFont = 0.0;

        /// <summary>
        /// Turn the legend (the key, in gnuplot terms) on or off.
        /// </summary>
        [DataMember]
        public bool ShowLegend = true;

        /// <summary>
        /// Aligns the legend (the key, in gnuplot terms) in (i) and outside (o) of the plot. 
        /// Valid alignments are: l=left, c=center, r=right for horizontal spacing and 
        /// t=top, c=center, b=bottom for vertical spacing. Ordering is {inside/outside,horizontal,vertical}
        /// </summary>
        [DataMember]
        public string[] LegendAlignment = null;

        /// <summary>
        /// Font size for the Gnuplot legend.
        /// </summary>
        [DataMember]
        public double LegendFont = 16.0;

        /// <summary>
        /// Orders the legend entries rowwise if set to true
        /// </summary>
        [DataMember]
        public bool LegendHorizontal = false;

        /// <summary>
        /// Position of legend, in graph coordinates (e.g. for a log-range, with values from 10 to 1000, this may be 10000 to print the legend right from the plot).
        /// </summary>
        [DataMember]
        public double[] LegendPosition = null;

        /// <summary>
        /// If specified, the maximum number of rows Gnuplot should use in the legend (aka. key).
        /// After this number of rows is exceeded, a new column should be started.
        /// </summary>
        [DataMember]
        public int? Legend_maxrows = null;

        /// <summary>
        /// Draws a box behind the key
        /// </summary>
        [DataMember]
        public bool LegendBox = false;

        /// <summary>
        /// Swaps entries of legend
        /// </summary>
        [DataMember]
        public bool LegendSwap = true;

        /// <summary>
        /// Numbers on the primary x-axis
        /// </summary>
        [DataMember]
        public bool ShowXtics = true;

        /// <summary>
        /// Numbers on the secondary x-axis
        /// </summary>
        [DataMember]
        public bool ShowX2tics = false;

        /// <summary>
        /// Numbers on the primary y-axis
        /// </summary>
        [DataMember]
        public bool ShowYtics = true;

        /// <summary>
        /// Numbers on the secondary y-axis
        /// </summary>
        [DataMember]
        public bool ShowY2tics = false;


        /// <summary>
        /// Optional Gnuplot left margin, units are character heights or widths.
        /// </summary>
        [DataMember]
        public double? lmargin = null;

        /// <summary>
        /// Optional Gnuplot right margin, units are character heights or widths.
        /// </summary>
        [DataMember]
        public double? rmargin = null;

        /// <summary>
        /// Optional Gnuplot top margin, units are character heights or widths.
        /// </summary>
        [DataMember]
        public double? tmargin = null;

        /// <summary>
        /// Optional Gnuplot bottom margin, units are character heights or widths.
        /// </summary>
        [DataMember]
        public double? bmargin = null;

        /// <summary>
        /// Tick marks on the primary x-axis; independent of the numbers (<see cref="ShowXtics"/>).
        /// </summary>
        [DataMember]
        public bool ShowXticMarks = true;

        /// <summary>
        /// Tick marks on the secondary x-axis; independent of the numbers (<see cref="ShowX2tics"/>).
        /// </summary>
        [DataMember]
        public bool ShowX2ticMarks = true;

        /// <summary>
        /// Tick marks on the primary y-axis; independent of the numbers (<see cref="ShowYtics"/>).
        /// </summary>
        [DataMember]
        public bool ShowYticMarks = true;

        /// <summary>
        /// Tick marks on the secondary y-axis; independent of the numbers (<see cref="ShowY2tics"/>).
        /// </summary>
        [DataMember]
        public bool ShowY2ticMarks = true;

        /// <summary>
        /// If true, one data unit on the primary x-axis has the same physical length as one data unit on the primary y-axis
        /// (e.g. to plot shapes without distortion); the axis box is shrunk accordingly.
        /// This cannot be combined with logarithmic or secondary axes (data on x2/y2, or any x2/y2 setting); 
        /// such combinations are rejected with an exception when plotting.
        /// </summary>
        [DataMember]
        public bool EqualAxisScale = false;

        /// <summary>
        /// Throws an exception if <see cref="EqualAxisScale"/> is set, but cannot be satisfied.
        /// </summary>
        internal void CheckEqualAxisScale() {
            if(!EqualAxisScale)
                return;
            if(LogX || LogY)
                throw new NotSupportedException("Plot2Ddata.EqualAxisScale cannot be combined with logarithmic axes (LogX, LogY).");
            if(LogX2 || LogY2 || ShowX2tics || ShowY2tics || X2label != null || Y2label != null
                || X2rangeMin != null || X2rangeMax != null || Y2rangeMin != null || Y2rangeMax != null
                || (dataGroups != null && dataGroups.Any(g => g != null && (g.UseX2 || g.UseY2))))
                throw new NotSupportedException("Plot2Ddata.EqualAxisScale cannot be combined with secondary (x2/y2) axes.");
        }

        /// <summary>
        /// Former versions could store raw gnuplot commands (`GnuplotCommandsB4Plotting`); 
        /// objects which contain such commands cannot be loaded anymore, 
        /// since silently discarding them would change the plot.
        /// </summary>
        [DataMember(Name = "GnuplotCommandsB4Plotting", EmitDefaultValue = false)]
        [JsonProperty("GnuplotCommandsB4Plotting", NullValueHandling = NullValueHandling.Ignore)]
        private string[] RemovedGnuplotCommands {
            get {
                return null;
            }
            set {
                if(value != null && value.Any(s => !string.IsNullOrWhiteSpace(s)))
                    throw new NotSupportedException("The stored Plot2Ddata object contains raw gnuplot commands (GnuplotCommandsB4Plotting), which are not supported anymore; "
                        + "replace them by Plot2Ddata settings (e.g. EqualAxisScale, ShowXticMarks): " + string.Join("; ", value));
            }
        }



        /// <summary>
        /// Modify Format, so all lines look distinct
        /// </summary>
        public void ModFormat() {
            (DashTypes dash, PointTypes point, LineColors color) RawFormat = ((DashTypes)1, (PointTypes)1, (LineColors)7);
            var dashesCount = Enum.GetNames(typeof(DashTypes)).Length;
            var pointsCount = Enum.GetNames(typeof(PointTypes)).Length;
            var colorsCount = Enum.GetNames(typeof(LineColors)).Length;
            foreach (var g in dataGroups) {
                var name = g.Name;

                // modify format
                ModDashType(name, RawFormat.dash);
                ModPointType(name, RawFormat.point);
                ModLineColor(name, RawFormat.color);

                // cycle formats
                RawFormat.point++;
                if((int)RawFormat.point > pointsCount) {
                    RawFormat.point = (PointTypes)1;
                    RawFormat.dash++;
                    if ((int)RawFormat.dash > dashesCount) {
                        RawFormat.dash = (DashTypes)1;
                        RawFormat.color--;
                        if ((int)RawFormat.color < 1) {
                            RawFormat.color = (LineColors)colorsCount;
                        }
                    }
                }
            }
        }

        /// <summary>
        /// Modification the dash type (<see cref="PlotFormat.DashType"/>).
        /// </summary>
        public void ModDashType(string[] SubKey, DashTypes[] DashType) {
            if (SubKey.Length != DashType.Length) {
                throw new ArgumentException();
            }

            foreach (var g in dataGroups) {
                for (int i = 0; i < SubKey.Length; i++) {
                    if (g.Name.Contains(SubKey[i]))
                        g.Format.DashType = DashType[i];
                }
            }
        }

        /// <summary>
        /// Modification the dash type (<see cref="PlotFormat.DashType"/>).
        /// </summary>
        public void ModDashType(string SubKey, DashTypes DashType) {
            this.ModDashType(new[] { SubKey }, new[] { DashType });
        }

        /// <summary>
        /// Modification the line color (<see cref="PlotFormat.LineColor"/>).
        /// </summary>
        public void ModLineColor(string SubKey, LineColors LineColor) {
            this.ModLineColor(new[] { SubKey }, new[] { LineColor });
        }

        /// <summary>
        /// Modification the line color (<see cref="PlotFormat.LineColor"/>).
        /// </summary>
        public void ModLineColor(string[] SubKey, LineColors[] LineColor) {
            if (SubKey.Length != LineColor.Length) {
                throw new ArgumentException();
            }

            foreach (var g in dataGroups) {
                for (int i = 0; i < SubKey.Length; i++) {
                    if (g.Name.Contains(SubKey[i]))
                        g.Format.LineColor = LineColor[i];
                }
            }
        }

        /// <summary>
        /// Modification the point type (<see cref="PlotFormat.PointType"/>).
        /// </summary>
        public void ModPointType(string[] SubKey, PointTypes[] PointType) {
            if (SubKey.Length != PointType.Length) {
                throw new ArgumentException();
            }

            foreach (var g in dataGroups) {
                for (int i = 0; i < SubKey.Length; i++) {
                    if (g.Name.Contains(SubKey[i]))
                        g.Format.PointType = PointType[i];
                }
            }
        }

        /// <summary>
        /// Modification the point type (<see cref="PlotFormat.PointType"/>).
        /// </summary>
        public void ModPointType(string SubKey, PointTypes PointType) {
            this.ModPointType(new[] { SubKey }, new[] { PointType });
        }



        /// <summary>
        /// Constructs a new, empty plot.
        /// </summary>
        public Plot2Ddata() {
            this.dataGroups = new XYvalues[0];
        }

        /// <summary>
        /// Constructs a new, lightweight <see cref="Plot2Ddata"/> for the given
        /// data.
        /// </summary>
        /// <param name="dataRows">
        /// For each (group) key: A data set of where the first index
        /// corresponds to the abscissas (a.k.a. the x-values) and the second
        /// index corresponds to the values at these abscissas (a.k.a. the
        /// y-values).
        /// </param>
        public Plot2Ddata(params KeyValuePair<string, double[][]>[] dataRows)
            : this() {
            this.dataGroups = dataRows.
                Select(p => new XYvalues(p.Key, p.Value[0], p.Value[1])).
                //OrderBy(p => p.Name).
                ToArray();
        }


        /// <summary>
        /// Constructs a new, lightweight <see cref="Plot2Ddata"/> for a single set
        /// of values.
        /// </summary>
        /// <param name="xyPairs">
        /// The abscissas a.k.a. x-coordinates paired with the corresponding
        /// y-values
        /// the y-values.
        /// </param>
        /// <param name="groupKey">
        /// An optional name of the given row.
        /// </param>
        public Plot2Ddata(IEnumerable<KeyValuePair<double, double>> xyPairs, string groupKey = "unnamed")
            : this() {
            this.dataGroups = new XYvalues[] {
                new XYvalues(
                    groupKey,
                    xyPairs.Select(p => p.Key).ToArray(),
                    xyPairs.Select(p => p.Value).ToArray())
            };
        }

        /// <summary>
        /// Constructs a new, lightweight <see cref="Plot2Ddata"/> for a single set
        /// of values.
        /// </summary>
        /// <param name="abscissas">
        /// The abscissas a.k.a. x-coordinates.
        /// </param>
        /// <param name="values">
        /// A set of values at the given <paramref name="abscissas"/>; a.k.a.
        /// the y-values.
        /// </param>
        /// <param name="groupKey">
        /// An optional name of the given row.
        /// </param>
        public Plot2Ddata(IEnumerable<double> abscissas, IEnumerable<double> values, string groupKey = "unnamed")
            : this() {
            this.dataGroups = new XYvalues[] {
                new XYvalues(groupKey, abscissas.ToArray(), values.ToArray())
            };
        }

        /// <summary>
        /// Copy constructor
        /// </summary>
        /// <param name="originalSet">
        /// Object to be copied from.
        /// </param>
        private Plot2Ddata(Plot2Ddata originalSet)
            : this() {
            this.dataGroups = originalSet.dataGroups;
            this.LogX = originalSet.LogX;
            this.LogY = originalSet.LogY;
        }

        /// <summary>
        /// Another copy constructor used by <see cref="Merge(Plot2Ddata[])"/> and <see cref="Extract"/>
        /// </summary>
        /// <param name="groups">
        /// The data groups (see <see cref="dataGroups"/>) to be included in
        /// the new object
        /// </param>
        private Plot2Ddata(params XYvalues[] groups) : this() {
            this.dataGroups = groups.
                //OrderBy(p => p.Name).
                ToArray();
        }

        /// <summary>
        /// Creates a new data set where <see cref="LogX"/> is to true. Useful
        /// for command chaining on the console.
        /// </summary>
        /// <returns>
        /// A copy of this object where <see cref="LogX"/> equals true.
        /// </returns>
        public Plot2Ddata WithLogX() {
            var set = new Plot2Ddata(this);
            set.LogX = true;
            return set;
        }

        /// <summary>
        /// Creates a new data set where <see cref="LogY"/> is to true. Useful
        /// for command chaining on the console.
        /// </summary>
        /// <returns>
        /// A copy of this object where <see cref="LogY"/> equals true.
        /// </returns>
        public Plot2Ddata WithLogY() {
            var set = new Plot2Ddata(this);
            set.LogY = true;
            return set;
        }

        /// <summary>
        /// 
        /// </summary>
        public Plot2Ddata Merge(params Plot2Ddata[] otherS) {
            var r = this;
            foreach(var p in otherS) {
                r = r.Merge(p);
            }
            return r;
        }

        /// <summary>
        /// Merges the this object and the given data set
        /// <paramref name="other"/> into a new data set (while making a deep
        /// copy of the data)
        /// </summary>
        /// <param name="other">
        /// The data set to be merged into this one
        /// </param>
        /// <returns>
        /// A data set containing all data in this object and
        /// <paramref name="other"/>
        /// </returns>
        public Plot2Ddata Merge(Plot2Ddata other) {
            if (this.LogX != other.LogX || this.LogY != other.LogY) {
                throw new Exception("Data sets have incompatible logarithmic scaling options");
            }

            IList<XYvalues> mergedGroups = new List<XYvalues>(this.dataGroups.Length + other.dataGroups.Length);
            mergedGroups.AddRange(this.dataGroups.Select(g => g.CloneAs()));
            foreach(XYvalues otherGroup in other.dataGroups) {
                int modCounter = 1;
                string NameMod(string name) {
                    if(modCounter == 1)
                        return name;
                    else
                        return name + "_(" + modCounter + ")";
                }


                while(this.dataGroups.Any(g => g.Name == NameMod(otherGroup.Name))) {
                    //throw new NotSupportedException(String.Format(
                    //    "Group key '{0}' exists in both data sets. This is not supported.",
                    //    otherGroup.Name));
                    modCounter++;
                }

                var otherGroupClone = otherGroup.CloneAs();
                otherGroupClone.Name = NameMod(otherGroup.Name);
                mergedGroups.Add(otherGroupClone);
            }

            Plot2Ddata result = new Plot2Ddata(mergedGroups.ToArray());
            result.LogX = this.LogX;
            result.LogY = this.LogY;
            result.ShowLegend = this.ShowLegend || other.ShowLegend;
            result.ShowXtics = this.ShowXtics || other.ShowXtics;
            result.ShowYtics = this.ShowYtics || other.ShowYtics;
            result.ShowX2tics = this.ShowX2tics || other.ShowX2tics;
            result.ShowY2tics = this.ShowY2tics || other.ShowY2tics;
            result.ShowXticMarks = this.ShowXticMarks || other.ShowXticMarks;
            result.ShowYticMarks = this.ShowYticMarks || other.ShowYticMarks;
            result.ShowX2ticMarks = this.ShowX2ticMarks || other.ShowX2ticMarks;
            result.ShowY2ticMarks = this.ShowY2ticMarks || other.ShowY2ticMarks;
            result.EqualAxisScale = this.EqualAxisScale || other.EqualAxisScale;
            return result;
        }

        /// <summary>
        /// Extracts the data rows whose the given
        /// <paramref name="groupNames"/> and creates new data set (while
        /// making a deep copy of the data)
        /// </summary>
        /// <param name="groupNames">
        /// The names of the groups to be selected
        /// </param>
        /// <returns>
        /// A data set containing all data corresponding to the groups with
        /// names in  <paramref name="groupNames"/>
        /// </returns>
        public Plot2Ddata Extract(params string[] groupNames) {
            return new Plot2Ddata(dataGroups.
                Where(g => groupNames.Contains(g.Name)).
                Select(g => g.CloneAs()).
                ToArray());
        }

        /// <summary>
        /// Subtracts data rows with the given <paramref name="groupNames"/>
        /// and creates new data set (while making a deep copy of the data)
        /// </summary>
        /// <param name="groupNames">
        /// The names of the groups to be excluded
        /// </param>
        /// <returns>
        /// A data set containing all data within this object, except of groups
        /// whose names are listed in <paramref name="groupNames"/>
        /// </returns>
        public Plot2Ddata Without(params string[] groupNames) {
            return new Plot2Ddata(dataGroups.
                Where(g => !groupNames.Contains(g.Name)).
                Select(g => g.CloneAs()).
                ToArray());
        }

        /// <summary>
        /// For each data row: Computes the regression coefficients for a
        /// linear fit to the data (or their respective logarithms depending on
        /// <see cref="LogX"/> and <see cref="LogY"/>).
        /// </summary>
        /// <returns>
        /// For each data row: A tuple where
        /// <see cref="Tuple{Double,Double}.Item1"/> and
        /// <see cref="Tuple{Double,Double}.Item2"/> denote the slope and the
        /// affine offset of the linear fit, respectively.
        /// </returns>
        /// <param name="SkipStart">
        /// Exclude some points at the begining
        /// </param>
        /// <param name="TrimEnd">
        /// Exclude some points at the end
        /// </param>
        public IEnumerable<KeyValuePair<string, double>> Regression(int SkipStart = 0, int TrimEnd = 0) {
            foreach (var group in dataGroups) {
                double[] xValues;
                if ((LogX && !group.UseX2) || (LogX2 && group.UseX2)) {
                    xValues = group.Abscissas.Select(x => x.Log10()).ToArray();
                } else {
                    xValues = group.Abscissas;
                }
                double xAvg = xValues.Average();

                double[] yValues;
                if ((LogY && !group.UseY2) || (LogY2 && group.UseY2)) {
                    yValues = group.Values.Select(y => y.Log10()).ToArray();
                } else {
                    yValues = group.Values;
                }

                if (SkipStart > 0) {
                    xValues = xValues.Skip(SkipStart).ToArray();
                    yValues = yValues.Skip(SkipStart).ToArray();
                }
                if (SkipStart > 0) {
                    xValues = xValues.Take(xValues.Length - TrimEnd).ToArray();
                    yValues = yValues.Take(xValues.Length - TrimEnd).ToArray();
                }


                double yAvg = yValues.Average();

                double v1 = 0.0;
                double v2 = 0.0;

                for (int i = 0; i < yValues.Length; i++) {
                    v1 += (xValues[i] - xAvg) * (yValues[i] - yAvg);
                    v2 += Math.Pow(xValues[i] - xAvg, 2);
                }

                yield return new KeyValuePair<string, double>(group.Name, v1 / v2);
            }
        }



        /// <summary>
        /// Saves a tabular summary of the stored data to a text file
        /// </summary>
        /// <param name="path">
        /// Path to the file
        /// </param>
        public void SaveTabularSummary(string path) {
            Console.WriteLine("Warning: Handling of logarithms still unclear in 'SaveToTextFile', Raw Data Written");

            // open file
            using (StreamWriter stw = new StreamWriter(path)) {
                stw.Write(this.ToString());
                stw.Close();
            }
        }

        /// <summary>
        /// Saves two text files: 
        /// 1) A tabular summary of the stored data, see <see cref="SaveTabular"/>
        /// 2) A table of the linear regression values, see <see cref="Regression"/>
        /// File name convention:
        /// 1) <paramref name="path"/>+Data.txt
        /// 1) <paramref name="path"/>+Rgrs.txt 
        /// </summary>
        /// <param name="path">
        /// Path to file
        /// </param>
        /// <param name="writeGroupName"></param>
        public void SaveTextFileToPublish(string path, bool writeGroupName = true) {
            // writing data
            string pathWithoutExt = System.IO.Path.ChangeExtension(path, null);
            string newPath = pathWithoutExt + "Data.txt";
            SaveTabular(newPath, writeGroupName);
            // writing regression
            newPath = pathWithoutExt + "Rgrs.txt";
            var regressionData = this.Regression();
            using (StreamWriter stw = new StreamWriter(newPath)) {
                if (writeGroupName) {
                    stw.WriteLine("\\$\\degree$ \t EOC");
                    foreach (var item in regressionData) {
                        stw.WriteLine(item.Key + "\t" + item.Value);
                    }
                } else {
                    foreach (var item in regressionData) {
                        stw.WriteLine( item.Value);
                    }
                }

                stw.Close();
            }
        }

        /// <summary>
        /// See <see cref="ToString(bool)"/>
        /// </summary>
        /// <returns></returns>
        public override string ToString() {
            return this.ToString(false);
        }

        /// <summary>
        /// Assembles a tabular summary of the data.
        /// </summary>
        /// <param name="includeBlockEndStatement">
        /// If true "end" is written at the end of every block of grouped points.
        /// This is needed for Gnuplot Output.
        /// </param>
        /// <returns></returns>
        public string ToString(bool includeBlockEndStatement) {
            StringWriter s = new StringWriter(NumberFormatInfo.InvariantInfo);
            // Name of the Dataset
            foreach (var group in dataGroups) {
                s.WriteLine("Grouping:{0}", group.Name);
                s.WriteLine("# x \t y");
                for (int i = 0; i < group.Abscissas.Length; i++) {
                    s.Write(group.Abscissas[i].ToString("E16", NumberFormatInfo.InvariantInfo));
                    s.Write("\t");
                    s.Write(group.Values[i].ToString("E16", NumberFormatInfo.InvariantInfo));
                    s.Write("\n");
                }
                if (includeBlockEndStatement) {
                    s.WriteLine("end");
                };
                s.Write("\n \n");
            }
            s.Flush();
            s.Close();

            return s.ToString();
        }

        /// <summary>
        /// Saves the data set set in a purely tabular format with the
        /// following layout:
        /// <code>
        /// group   x   y
        /// groupName1  1   2
        /// groupName1  2   3
        /// groupName1  3   3
        /// groupName2  1   3
        /// groupName2  2   4
        /// groupName2  3   2
        /// </code>
        /// </summary>
        public void SaveTabular(string path, bool writeGroupName) {
            using (StreamWriter s = new StreamWriter(path)) {
                if (writeGroupName) {
                    s.WriteLine("group\tx\ty");
                } else {
                    s.WriteLine("x\ty");
                }
                foreach (var group in dataGroups) {
                    for (int i = 0; i < group.Abscissas.Length; i++) {
                        if (writeGroupName) {
                            s.Write(group.Name + "\t");
                        }
                        s.Write(group.Abscissas[i].ToString("E16", NumberFormatInfo.InvariantInfo) + "\t");
                        s.Write(group.Values[i].ToString("E16", NumberFormatInfo.InvariantInfo));
                        s.WriteLine();
                    }
                }
            }
        }

        static void MySwap<T>(ref T o1, ref T o2) {
            T t = o1;
            o1 = o2;
            o2 = t;
        }

        /// <summary>
        /// swaps all settings and graphs from primary to secondary Y-axis ('y to y2'), and vice-versa 
        /// </summary>
        public void SwapYaxes() {
            MySwap(ref this.Ylabel, ref this.Y2label);
            MySwap(ref this.YrangeMin, ref this.Y2rangeMin);
            MySwap(ref this.YrangeMax, ref this.Y2rangeMax);
            MySwap(ref this.LogY, ref this.LogY2);
            MySwap(ref this.ShowYtics, ref this.ShowY2tics);
            MySwap(ref this.ShowYticMarks, ref this.ShowY2ticMarks);

            foreach (var xy in this.dataGroups) {
                xy.UseY2 = !xy.UseY2;
            }
        }

        /// <summary>
        /// swaps all settings and graphs from primary to secondary X-axis ('x to x2'), and vice-versa 
        /// </summary>
        public void SwapXaxes() {
            MySwap(ref this.Xlabel, ref this.X2label);
            MySwap(ref this.XrangeMin, ref this.X2rangeMin);
            MySwap(ref this.XrangeMax, ref this.X2rangeMax);
            MySwap(ref this.LogX, ref this.LogX2);
            MySwap(ref this.ShowXtics, ref this.ShowX2tics);
            MySwap(ref this.ShowXticMarks, ref this.ShowX2ticMarks);

            foreach (var xy in this.dataGroups) {
                xy.UseX2 = !xy.UseX2;
            }
        }


        /// <summary>
        /// Writes plot commands to a gnuplot object.
        /// </summary>
        public void ToGnuplot(Gnuplot gp) {
            //gp.Cmd($"set terminal enhanced font \"Helvetica, 30\" ");
            CheckEqualAxisScale();

            // =======
            // margins
            // =======
            {
                if (lmargin != null) {
                    gp.Cmd("set lmargin {0:0.####e-00}", this.lmargin.Value);
                } else {
                    gp.Cmd("unset lmargin ");
                }

                if (rmargin != null) {
                    gp.Cmd("set rmargin {0:0.####e-00}", this.rmargin.Value);
                } else {
                    gp.Cmd("unset rmargin ");
                }

                if (tmargin != null) {
                    gp.Cmd("set tmargin {0:0.####e-00}", this.tmargin.Value);
                } else {
                    gp.Cmd("unset tmargin ");
                }

                if (bmargin != null) {
                    gp.Cmd("set bmargin {0:0.####e-00}", this.bmargin.Value);
                } else {
                    gp.Cmd("unset bmargin ");
                }

            }

            // ============
            // log settings
            // ============
            {
                if (this.LogX) {
                    gp.Cmd("set logscale x " + this.LogBaseX);
                } else {
                    gp.Cmd("unset logscale x");
                }

                if (this.LogY) {
                    gp.Cmd("set logscale y " + this.LogBaseY);
                } else {
                    gp.Cmd("unset logscale y");
                }

                if (this.LogX2) {
                    gp.Cmd("set logscale x2 " + this.LogBaseX);
                } else {
                    gp.Cmd("unset logscale x2");
                }

                if (this.LogY2) {
                    gp.Cmd("set logscale y2 " + this.LogBaseY);
                } else {
                    gp.Cmd("unset logscale y2");
                }
            }

            // ==========
            // axis range 
            // ==========

            {
                if ((this.XrangeMax != null) != (this.XrangeMin != null)) {
                    throw new ArgumentException("X range minimum and maximum must be set either both or none.");
                }
                if ((this.YrangeMax != null) != (this.YrangeMin != null)) {
                    throw new ArgumentException("Y range minimum and maximum must be set either both or none.");
                }

                if (this.XrangeMin != null) {
                    if (this.XrangeMin.Value >= this.XrangeMax.Value)
                        throw new ArgumentException("X range maximum must be grater than minimum.");

                    gp.SetXRange(this.XrangeMin.Value, this.XrangeMax.Value);
                } else {
                    gp.SetXAutorange();
                }

                if (this.YrangeMin != null) {
                    if (this.YrangeMin.Value >= this.YrangeMax.Value)
                        throw new ArgumentException("Y range maximum must be grater than minimum.");

                    gp.SetYRange(this.YrangeMin.Value, this.YrangeMax.Value);
                } else {
                    gp.SetYAutorange();
                }


                if ((this.X2rangeMax != null) != (this.X2rangeMin != null)) {
                    throw new ArgumentException("X2 range minimum and maximum must be set either both or none.");
                }
                if ((this.Y2rangeMax != null) != (this.Y2rangeMin != null)) {
                    throw new ArgumentException("Y2 range minimum and maximum must be set either both or none.");
                }

                if (this.X2rangeMin != null) {
                    if (this.X2rangeMin.Value >= this.X2rangeMax.Value)
                        throw new ArgumentException("X range maximum must be grater than minimum.");

                    gp.SetX2Range(this.X2rangeMin.Value, this.X2rangeMax.Value);
                } else {
                    gp.SetX2Autorange();
                }

                if (this.Y2rangeMin != null) {
                    if (this.Y2rangeMin.Value >= this.Y2rangeMax.Value)
                        throw new ArgumentException("Y2 range maximum must be grater than minimum.");

                    gp.SetY2Range(this.Y2rangeMin.Value, this.Y2rangeMax.Value);
                } else {
                    gp.SetY2Autorange();
                }
            }

            // ========================
            // labels, title, legend...
            // ========================
            {
                gp.SetXLabel(this.Xlabel);
                gp.SetYLabel(this.Ylabel);
                gp.SetX2Label(this.X2label);
                gp.SetY2Label(this.Y2label);

                if (this.LabelTitleFont != 0.0) {
                    gp.Cmd($"set xlabel font ',{this.LabelTitleFont}'");
                    gp.Cmd($"set ylabel font ',{this.LabelTitleFont}'");
                }

                gp.SetTitle(this.Title);

                if(this.TitleFont != 0.0) {
                    gp.Cmd($"set title font ',{this.TitleFont}'");
                }

                if (this.ShowLegend) {
                    gp.Cmd("unset key");
                    string command = $"set key font \",{this.LegendFont}\" ";

                    if ((this.LegendPosition != null) && (this.LegendAlignment != null))
                        System.Console.Error.WriteLine("legend position and legend alignment is set. Choose only one of them! Ignoring alignment ...");

                    if (this.LegendPosition != null) {
                        command += String.Format("at {1:0.####e-00},{2:0.####e-00} vertical maxrows {0} ", this.Legend_maxrows != null ? this.Legend_maxrows.Value : this.dataGroups.Length, this.LegendPosition[0], this.LegendPosition[1]);
                    } else if (this.LegendAlignment != null) {
                        Dictionary<string, string> alignments = new Dictionary<string, string>();
                        alignments.Add("r", "right");
                        alignments.Add("c", "center");
                        alignments.Add("l", "left");
                        alignments.Add("b", "bottom");
                        alignments.Add("t", "top");

                        switch (LegendAlignment[0]) {
                            case "o":
                                //alignment within plotboundary
                                command += "outside ";
                                break;
                            case "i":
                                //alignement within graphyboundary
                                command += "inside ";
                                break;
                            default:
                                throw new ArgumentException("this style is not specified: use [i/o]");
                        }

                        for (int i = 1; i <= 2; i++)
                            foreach (KeyValuePair<string, string> kvp in alignments) {
                                if (LegendAlignment[i] == kvp.Key)
                                    command += kvp.Value + " ";
                            }
                        if(this.Legend_maxrows != null)
                            command += $" maxrows {this.Legend_maxrows.Value} ";

                    } else {
                        //throw new ArgumentNullException("no alignment or position chosen");

                        if(this.Legend_maxrows != null)
                            command += $" maxrows {this.Legend_maxrows.Value} ";
                    }

                    if (this.LegendHorizontal == true)
                        command += "horizontal ";

                    if (this.LegendSwap == true)
                        command += "Left reverse ";

                    if (this.LegendBox == true)
                        command += "box opaque ";

                    //System.Console.WriteLine(command);
                    gp.Cmd(command);
                } else {
                    gp.Cmd("set key off");
                }
            }

            // ====
            // tics
            // ====
            {
                if (this.ShowXtics) {
                    if (this.LogX){
                        gp.Cmd("set xtics format \"" + this.LogBaseX + "^{%L}\" ");
                        gp.Cmd("set xtics offset 0, 0-0.4 font \"sans, 18\" ");
                        gp.Cmd($"set xtics font \"sans, {this.LabelFont}\" ");
                    }
                    else
                        gp.Cmd("set xtics ");
                } else {
                    gp.Cmd("set xtics format \" \" "); // shows ticks/marks, but hides numbers
                }

                if (this.ShowX2tics) {
                    if (this.LogX2)
                        gp.Cmd("set x2tics format \"" + this.LogBaseX + "^{%L}\" ");
                    else
                        gp.Cmd("set x2tics ");
                } else {
                    gp.Cmd("set x2tics format \" \" "); // shows ticks/marks, but hides numbers
                }

                if (this.ShowYtics) {
                    if (this.LogY){
                        gp.Cmd("set ytics format \"" + this.LogBaseY + "^{%L}\" ");
                        gp.Cmd($"set ytics font \"sans, {this.LabelFont}\" ");
                    }else
                        gp.Cmd("set ytics ");
                } else {
                    gp.Cmd("set ytics format \" \" "); // shows ticks/marks, but hides numbers
                }

                if (this.ShowY2tics) {
                    if (this.LogY2)
                        gp.Cmd("set y2tics format \"" + this.LogBaseY + "^{%L}\" ");
                    else
                        gp.Cmd("set y2tics ");
                } else {
                    //gp.Cmd("unset y2tics");
                    gp.Cmd("set y2tics format \" \" "); // shows ticks/marks, but hides numbers
                }
            }

            // ===============================
            // tick marks and equal axis scale
            // ===============================
            {
                // gnuplot settings persist within a multiplot; so, reset only what was changed by a previous plot on the same object
                foreach(var (axis, marks, labels) in new[] {
                    ("x", this.ShowXticMarks, this.ShowXtics), ("y", this.ShowYticMarks, this.ShowYtics),
                    ("x2", this.ShowX2ticMarks, this.ShowX2tics), ("y2", this.ShowY2ticMarks, this.ShowY2tics) }) {
                    if(!marks) {
                        gp.Cmd($"set {axis}tics scale 0,0");
                        gp.ChangedSettings.Add(axis + "marks");
                    } else if(gp.ChangedSettings.Remove(axis + "marks")) {
                        gp.Cmd($"set {axis}tics scale default");
                    }

                    if(!labels) {
                        gp.ChangedSettings.Add(axis + "labels");
                    } else if(gp.ChangedSettings.Remove(axis + "labels")) {
                        bool log = axis switch { "x" => this.LogX, "y" => this.LogY, "x2" => this.LogX2, _ => this.LogY2 };
                        if(!log)
                            gp.Cmd($"set format {axis} \"% h\"");
                    }
                }

                if(this.EqualAxisScale) {
                    gp.Cmd("set size ratio -1");
                    gp.ChangedSettings.Add("ratio");
                } else if(gp.ChangedSettings.Remove("ratio")) {
                    gp.Cmd("set size noratio");
                }
            }

            // =================
            // finally, plotting
            // =================
            {
                foreach (var xyData in this.dataGroups) {
                    gp.PlotXY(xyData.Abscissas, xyData.Values, xyData.Name, xyData.Format, useX2: xyData.UseX2, useY2: xyData.UseY2, deferred: true);
                }

                gp.WriteDeferredPlotCommands();
            }
        }


        /// <summary>
        /// saves a JSON-serialized version of this object in file <paramref name="FileName"/>
        /// </summary>
        public void SaveToTextFile(string FileName) {
            File.WriteAllText(FileName, Serialize());
        }

        /// <summary>
        /// conversion of this object into a JSON stream
        /// </summary>
        public string Serialize() {
            return ilPSP.ConfigFileIOUtils.Serialize(this);
        }

        /// <summary>
        /// loads a <see cref="Plot2Ddata"/> object from JSON serialized file
        /// </summary>
        public static Plot2Ddata LoadFromTextFile(string FileName) {
            return Deserialize(File.ReadAllText(FileName));
        }

        /// <summary>
        /// loads a <see cref="Plot2Ddata"/> object from a JSON string representation
        /// </summary>
        public static Plot2Ddata Deserialize(string JsonRepresentation) {
            return ilPSP.ConfigFileIOUtils.Deserialize<Plot2Ddata>(JsonRepresentation);
        }

    }
}
