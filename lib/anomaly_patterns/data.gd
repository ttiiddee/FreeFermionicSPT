# Native 1D/2D catalog jobs and exact JSON export.
#! @ChapterInfo Anomaly-pattern data, Reproducing a low-dimensional calculation
#! @Arguments dimension[, kind]
#! @Returns a list of symmetry-input records
#! @Description List the native catalog inputs in physical dimension 1 or 2. The optional <A>kind</A> is <C>"point"</C> for ordinary groups, <C>"magnetic-point"</C> for magnetic groups, or <C>"all"</C> (default) for both.
#! Each job contains the template <C>input</C>, group name <C>Gcry</C>, electron lift (<C>spin</C> is 0 for spinless and 1 for spin-half), and a unique <C>id</C>. Select an ordinary job by <C>azClass</C> or a magnetic job by <C>system</C> (<C>"TI"</C> or <C>"TSC"</C>).
#! @InsertChunk anomaly catalog inputs example
DeclareGlobalFunction("LowDimensionalAnomalyInputs");

#! @ChapterInfo Anomaly-pattern data, Reproducing a low-dimensional calculation
#! @Arguments job
#! @Returns a result record suitable for the data viewer
#! @Description Supply one job from <Ref Func="LowDimensionalAnomalyInputs"/>. GAP computes the bulk classification and the pattern subgroups from the symmetry template in <C>job.input</C>.
#! Read <C>classification</C> for the bulk coordinate moduli. Each record in <C>anomalypatterns</C> names a region and carries <C>computed</C>. If true, <C>KGroup</C> contains subgroup generators in the bulk coordinates. If false, any available bounds are in <C>lowerBound</C> and <C>upperBound</C>. <C>complete</C> is true when every region has a computed subgroup.
#! @InsertChunk anomaly catalog row example
DeclareGlobalFunction("CalculateLowDimensionalAnomalyInput");

#! @ChapterInfo Anomaly-pattern data, Reproducing a low-dimensional calculation
#! @Arguments d, kind, directory
#! @Returns the number of exported inputs
#! @Description Calculate every catalog input in dimension <A>d</A> (1 or 2) for the selected <A>kind</A> (<C>"point"</C>, <C>"magnetic-point"</C> or <C>"all"</C>). Supply an existing directory as a path string or a GAP directory object. The function writes one file named <C>job.id</C> followed by <C>.json</C> per input, replacing existing files of the same name.
#! @InsertChunk anomaly catalog batch example
DeclareGlobalFunction("CalculateLowDimensionalAnomalyCatalog");

#! @ChapterInfo Anomaly-pattern data, Reproducing a low-dimensional calculation
#! @Arguments value
#! @Returns a JSON string
#! @Description Serialize a result record from <Ref Func="CalculateLowDimensionalAnomalyInput"/> or a list of such records. Classification coordinates remain integers. Nonintegral exact geometry values are encoded as strings containing GAP expressions.
#! @InsertChunk anomaly catalog json example
DeclareGlobalFunction("LowDimensionalAnomalyJSON");

# Internal row conversion, also used by exact same-algebra checks.
DeclareGlobalFunction("LowDimensionalAnomalyRow");
