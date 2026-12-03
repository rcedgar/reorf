#include <condition_variable>
#include <deque>
#include <functional>
#include <mutex>
#include <thread>
#include "myutils.h"
#include "alpha.h"
#include "fastaseqsource.h"
#include "objmgr.h"
#include "seqinfo.h"
#include "translator.h"

// -getorfs and -getorfs_serratus
//
// Both commands find ORFs and can write the same files. Defaults differ so
// that existing command lines keep their results.
//
//   -getorfs            linear, unless -circular, -single_endless, or
//                       -double_endless is set
//   -getorfs_serratus   circular, unless -linear is set
//
// Outputs, each written only when its filename is set. Sequence files list
// every qualifying ORF unless -longest_orf or -longest_orf_per_strand is set.
//   -output    amino-acid ORF FASTA. The terminal stop codon is omitted
//              unless -orfstyle includes 8.
//   -ntout     nucleotide ORF FASTA, same records and labels as -output.
//   -fevout    Serratus TSV: input label, tab, maxorf=...
//              Without -longest_orf, stop-free frames are classified
//              (maxorf=endless-single, -double, -multi/..., -startless/...).
//              maxorf=LEN/PCT is written only when no selected frame is
//              endless. LEN is the single longest ORF across those frames,
//              not one ORF per strand. PCT is 100 * amino-acid length /
//              nucleotide length. With -longest_orf the line is always
//              maxorf=LEN/PCT for the one selected ORF, including when a
//              frame is endless. With -longest_orf_per_strand the line is
//              maxorf_plus=LEN/PCT, tab, maxorf_minus=LEN/PCT; a strand with
//              no ORF is left out. A sequence with nothing to report produces
//              no line.
//   -alnout    Forward nucleotide sequence on one row, then one row per
//              reported ORF.
//              Each amino acid is the single-letter code placed on the middle
//              base of its codon ('*' = stop). The terminal stop is shown
//              once, including when FASTA omits it. Rows are split into blocks
//              of 100 nucleotides unless -fasta_cols is set (0 = one block).
//              FASTA line length stays 80 when -fasta_cols is omitted.
//              Two spaces and a label follow each row: the input FASTA label
//              on the nucleotide row, the FASTA ORF label on an ORF row.
//              A blank line separates blocks.
//
// Other options:
//   -frame              report this frame only (+1,+2,+3,-1,-2,-3)
//   -plus_only          ignore minus frames
//   -minus_only         ignore plus frames
//   -longest_orf        report only the longest ORF in every output file.
//                       Greater codon length wins. Equal length prefers the
//                       plus strand. The same strand keeps the earlier ORF
//                       (+1,+2,+3,-1,-2,-3, then the order found in the frame).
//                       orfN stays the index from the full list.
//   -longest_orf_per_strand
//                       report the longest plus-strand ORF and the longest
//                       minus-strand ORF (at most two per sequence, plus
//                       first). Ties keep the earlier ORF as above. Cannot
//                       be combined with -longest_orf.
//   -mincodons          minimum ORF length in codons (default 30)
//   -maxorfnpct P       discard an ORF if more than P percent of its
//                       nucleotides are N (default 25). The stop codon
//                       counts only when -orfstyle includes 8. Discarded
//                       ORFs get no orfN index. In -fevout, a stop-free
//                       frame over the limit is not counted as endless.
//   -orfstyle N         USEARCH bit field, applied only when this option is
//                       set. Omitting it keeps methionine-to-stop ORFs (stop
//                       omitted) and a stop-free ORF from the first methionine,
//                       or from the first codon if there is no methionine.
//                       That is not the same as -orfstyle 5.
//                         1  ORF may start at the first codon
//                         2  ORF may start on the codon after a stop
//                         4  linear ORF may end on the last codon
//                         8  include the terminal stop as *
//                       USEARCH's usual value is 5 (1+4). On a circular
//                       sequence an open tail is closed at the next stop
//                       across the origin, replacing the ORF that would
//                       end at that stop. A circular frame with no stop is
//                       still one endless ORF; bit 1 starts that ORF at the
//                       first codon. A linear frame with no stop is reported
//                       only when bit 4 is set and a start is allowed.
//   -sep                label field separator (default space)
//   -circular           force circular topology
//   -linear             force linear topology
//   -single_endless     keep sequences with an endless ORF on exactly one
//                       strand; write only endless ORFs; forces circular
//   -double_endless     keep sequences with an endless ORF on both strands;
//                       write only endless ORFs; forces circular
//   -code               NCBI genetic code (default 1)
//   -threads N          worker threads (default: one per core, at most 10).
//                       Output is the same for any thread count.
//
// -circular and -linear together is an error. -linear with -single_endless
// or -double_endless is an error. Endless-sequence filtering inspects every
// valid frame; ORF records are then taken from the selected frames.
//
// ORF label:
//   <input><sep>orfN<sep>codeC<sep>start-end/len(+frame)[Ce|Co][m]
// Ce = circular endless, length divisible by 3
// Co = circular endless, length not divisible by 3
// m  = endless ORF with no methionine

void GetFevStr(const byte *Q, uint QL, bool Circular, const vector<int> &Frames,
  uint MinCodonCount, double MaxOrfNPct, bool PlusOnly, bool MinusOnly,
  string &Str);

void Usage()
	{
	fprintf(stdout,
"\n"
"Usage:\n"
"  reorf -getorfs fasta [options]\n"
"  reorf -getorfs_serratus fasta [options]\n"
"  reorf -h, --help\n"
"\n"
"Commands: version, log_tables, translate, getorfs, getorfs_serratus,\n"
"  endless_prob, rotate_motif, bipal, mutable, phasim, bicodons, wobblemers,\n"
"  translatede, wobblesim, dsdn, freq3, freq3afa, evolve_neutral, compos\n"
"\n"
"-getorfs is linear unless -circular, -single_endless, or -double_endless\n"
"is set. -getorfs_serratus is circular unless -linear is set.\n"
"\n"
"Outputs, written only when the filename is set. Sequence files list every\n"
"qualifying ORF unless -longest_orf or -longest_orf_per_strand is set.\n"
"  -output    amino-acid ORF FASTA. The terminal stop is omitted unless\n"
"             -orfstyle includes 8.\n"
"  -ntout     nucleotide ORF FASTA, same records and labels as -output.\n"
"  -fevout    Serratus TSV: input label, tab, maxorf=...\n"
"  -alnout    forward nucleotide row, then one row per reported ORF.\n"
"             Each amino acid is placed on the middle base of its codon\n"
"             ('*' = stop). The terminal stop is shown once. Blocks are 100\n"
"             nucleotides unless -fasta_cols is set (0 = one block).\n"
"\n"
"Other options:\n"
"  -frame F         this frame only (+1,+2,+3,-1,-2,-3)\n"
"  -plus_only       ignore minus frames\n"
"  -minus_only      ignore plus frames\n"
"  -longest_orf     report only the longest ORF\n"
"  -longest_orf_per_strand\n"
"                   report the longest ORF on each strand (plus first)\n"
"  -mincodons N     minimum ORF length in codons (default 30)\n"
"  -maxorfnpct P    discard ORF if more than P%% of its nts are N (default 25)\n"
"  -orfstyle N      USEARCH bit field, used only when this option is set.\n"
"                   Omitting it keeps methionine-to-stop ORFs, with the stop\n"
"                   omitted, and a stop-free ORF from the first methionine\n"
"                   or from the first codon when there is no methionine.\n"
"                   Omitting it is not the same as -orfstyle 5.\n"
"                     1  ORF may start at the first codon\n"
"                     2  ORF may start on the codon after a stop\n"
"                     4  linear ORF may end on the last codon\n"
"                     8  include the terminal stop as *\n"
"                   USEARCH's usual value is 5 (1+4). On a circular sequence\n"
"                   an open tail is closed at the next stop across the origin,\n"
"                   replacing the ORF that would end at that stop.\n"
"                   A circular frame with no stop is still one endless ORF;\n"
"                   bit 1 starts that ORF at the first codon. A linear frame\n"
"                   with no stop is reported only when bit 4 is set and a\n"
"                   start is allowed. Bit 8 counts the stop toward -mincodons.\n"
"  -sep S           label field separator (default space)\n"
"  -circular        force circular topology\n"
"  -linear          force linear topology\n"
"  -single_endless  one endless strand; write only endless ORFs; circular\n"
"  -double_endless  endless ORF on both strands; write only those; circular\n"
"  -code N          NCBI genetic code (default 1)\n"
"  -threads N       worker threads (default: one per core, at most 10)\n"
"\n"
"-circular and -linear together is an error. -linear with -single_endless\n"
"or -double_endless is an error. -longest_orf with -longest_orf_per_strand\n"
"is an error.\n"
"\n"
"ORF label:\n"
"  <input><sep>orfN<sep>codeC<sep>start-end/len(+frame)[Ce|Co][m]\n"
"  Ce  circular endless, length divisible by 3\n"
"  Co  circular endless, length not divisible by 3\n"
"  m   endless ORF with no methionine\n"
"\n");
	}

void GetFrames(vector<int> &Frames)
	{
	Frames.clear();
	if (optset_frame)
		{
		int Frame = atoi(opt(frame).c_str());
		Frames.push_back(Frame);
		}
	else
		{
		Frames.push_back(+1);
		Frames.push_back(+2);
		Frames.push_back(+3);
		Frames.push_back(-1);
		Frames.push_back(-2);
		Frames.push_back(-3);
		}
	}

struct OrfHit
	{
	string Label;
	string AaSeq;
	string NtSeq;
	string AlnRow;
	uint AaLength = 0;
	int Frame = 0;
	};

static string MakeAlnRow(const Translator &T, uint AaStart, uint AaLength,
  bool HasStop)
	{
	const uint NtL = T.m_NtL;
	string Row(NtL, ' ');
	for (uint Off = 0; Off < AaLength; ++Off)
		{
		uint Pos = T.GetNtPos(AaStart + Off, 1);
		asserta(Pos < NtL);
		asserta(Row[Pos] == ' ');
		Row[Pos] = (char) T.GetAa(AaStart + Off);
		}
// Bit 8 already stored the stop as the last codon.
	bool StopAtEnd = (AaLength > 0 && T.IsStop(AaStart + AaLength - 1));
	if (HasStop && !StopAtEnd)
		{
		uint StopAa = AaStart + AaLength;
		uint Pos = T.GetNtPos(StopAa, 1);
		asserta(Pos < NtL);
		asserta(Row[Pos] == ' ');
		Row[Pos] = (char) T.GetAa(StopAa);
		}
	return Row;
	}

static void AppendFrameOrfs(const Translator &T, const string &Label,
  const string &Sep, uint &OrfIndex, bool EndlessOnly, double MaxOrfNPct,
  bool PlusOnly, bool MinusOnly, bool WantAa, bool WantNt, bool WantAln,
  vector<OrfHit> &Hits)
	{
	const uint NtL = T.m_NtL;
	const vector<uint> &AaStarts = T.m_OrfAaStarts;
	const vector<uint> &AaLengths = T.m_OrfAaLengths;
	const vector<bool> &HasStops = T.m_OrfHasStops;
	const vector<bool> &HasMets = T.m_OrfHasMets;
	const vector<bool> &EndlessVec = T.m_OrfEndless;

	const uint N = SIZE(AaStarts);
	asserta(SIZE(AaLengths) == N);
	asserta(SIZE(HasStops) == N);
	asserta(SIZE(HasMets) == N);
	asserta(SIZE(EndlessVec) == N);

	int Frame = T.m_Frame;
	if (PlusOnly && Frame < 0)
		return;
	if (MinusOnly && Frame > 0)
		return;

	for (uint i = 0; i < N; ++i)
		{
		uint AaStart = AaStarts[i];
		uint AaLength = AaLengths[i];
		bool HasStop = HasStops[i];
		bool HasMet = HasMets[i];
		bool Endless = EndlessVec[i];

		if (EndlessOnly && !Endless)
			continue;
		if (T.GetNPct(AaStart, AaLength) > MaxOrfNPct)
			continue;

		uint NtStart = T.GetNtPos(AaStart, 0);
		uint NtEnd = NtStart + 3*AaLength - 1;

		++OrfIndex;
		OrfHit Hit;
		Hit.AaLength = AaLength;
		Hit.Frame = Frame;
		Hit.Label = Label;
		Hit.Label += Sep;
		Psa(Hit.Label, "orf%u", OrfIndex);
		Hit.Label += Sep;
		Psa(Hit.Label, "code%u", GetNCBICodeNr());
		Hit.Label += Sep;
		Psa(Hit.Label, "%u-%u/%u(%+d)",
		  NtStart + 1, NtEnd + 1, NtL, Frame);
		if (Endless)
			{
			if (NtL%3 == 0)
				Hit.Label += "Ce";
			else
				Hit.Label += "Co";
			if (!HasMet)
				Hit.Label += "m";
			}

		if (WantAa)
			T.GetAaSubStr(AaStart, AaLength, Hit.AaSeq);
		if (WantNt)
			T.GetNtSubStr(AaStart, AaLength, Hit.NtSeq);
		if (WantAln)
			Hit.AlnRow = MakeAlnRow(T, AaStart, AaLength, HasStop);
		Hits.push_back(Hit);
		}
	}

// Longer codon count wins. Equal length prefers plus strand over minus.
// Same strand keeps the earlier hit.
static void KeepLongestOrf(vector<OrfHit> &Hits)
	{
	const uint N = SIZE(Hits);
	if (N <= 1)
		return;

	uint Best = 0;
	for (uint i = 1; i < N; ++i)
		{
		const OrfHit &Cand = Hits[i];
		const OrfHit &Win = Hits[Best];
		if (Cand.AaLength > Win.AaLength)
			Best = i;
		else if (Cand.AaLength == Win.AaLength &&
		  Cand.Frame > 0 && Win.Frame < 0)
			Best = i;
		}
	if (Best != 0)
		Hits[0] = Hits[Best];
	Hits.resize(1);
	}

// Longest plus-strand hit, then longest minus-strand hit. A strand with no
// hit contributes nothing. Ties keep the earlier hit.
static void KeepLongestOrfPerStrand(vector<OrfHit> &Hits)
	{
	const uint N = SIZE(Hits);
	int BestPlus = -1;
	int BestMinus = -1;
	for (uint i = 0; i < N; ++i)
		{
		int &Best = (Hits[i].Frame > 0 ? BestPlus : BestMinus);
		if (Best < 0 || Hits[i].AaLength > Hits[Best].AaLength)
			Best = int(i);
		}
	vector<OrfHit> Kept;
	if (BestPlus >= 0)
		Kept.push_back(Hits[BestPlus]);
	if (BestMinus >= 0)
		Kept.push_back(Hits[BestMinus]);
	Hits.swap(Kept);
	}

static void SeqToFastaStr(string &Str, const char *Seq, uint L,
  const string &Label, uint RowLen)
	{
	if (L == 0)
		return;
	Str += '>';
	Str += Label;
	Str += '\n';
	if (RowLen == 0)
		{
		Str.append(Seq, L);
		Str += '\n';
		return;
		}
	for (uint From = 0; From < L; From += RowLen)
		{
		uint n = min(RowLen, L - From);
		Str.append(Seq + From, n);
		Str += '\n';
		}
	}

static void AlnRowToStr(string &Str, const char *Row, uint n,
  const string &Label)
	{
	Str.append(Row, n);
	Str += "  ";
	Str += Label;
	Str += '\n';
	}

static void AlnoutToStr(string &Str, const char *Nt, uint NtL,
  const string &Label, const vector<OrfHit> &Hits, uint Cols)
	{
	if (NtL == 0)
		return;

	uint Block = Cols;
	if (Block == 0)
		Block = NtL;

	for (uint i = 0; i < SIZE(Hits); ++i)
		asserta(SIZE(Hits[i].AlnRow) == NtL);

	for (uint From = 0; From < NtL; )
		{
		uint n = NtL - From;
		if (n > Block)
			n = Block;
		AlnRowToStr(Str, Nt + From, n, Label);
		for (uint i = 0; i < SIZE(Hits); ++i)
			AlnRowToStr(Str, Hits[i].AlnRow.c_str() + From, n, Hits[i].Label);
		Str += '\n';
		From += n;
		}
	}

///////////////////////////////////////////////////////////////////////////
// Multi-threaded pipeline.
//
// A reader thread parses the FASTA file into batches of sequences. OpenMP
// threads (-threads) process the sequences of a batch in parallel, each
// appending its output to per-sequence strings. A writer thread writes the
// strings in input order, so output is identical for any thread count.
// A fixed pool of batches limits memory and makes the reader wait when
// processing or writing falls behind.
///////////////////////////////////////////////////////////////////////////

struct PipeSeq
	{
	string Label;
	string Seq;
	};

// One string per output file per sequence.
static const uint PIPE_OUTS = 4;

struct PipeOut
	{
	string Str[PIPE_OUTS];
	};

struct PipeBatch
	{
	vector<PipeSeq> Seqs;
	vector<PipeOut> Outs;
	uint Count = 0;
	uint64 FilePos = 0;
	};

// Blocking FIFO. A null pointer marks end of input.
class BatchQueue
	{
	mutex m_Lock;
	condition_variable m_CV;
	deque<PipeBatch *> m_Q;

public:
	void Push(PipeBatch *B)
		{
			{
			lock_guard<mutex> Guard(m_Lock);
			m_Q.push_back(B);
			}
		m_CV.notify_one();
		}

	PipeBatch *Pop()
		{
		unique_lock<mutex> Guard(m_Lock);
		m_CV.wait(Guard, [this] { return !m_Q.empty(); });
		PipeBatch *B = m_Q.front();
		m_Q.pop_front();
		return B;
		}
	};

typedef function<void(const PipeSeq &, Translator &, PipeOut &)> PipeFn;

static void RunPipeline(const string &InputFileName,
  FILE *Files[PIPE_OUTS], const PipeFn &Fn)
	{
	const uint ThreadCount = GetRequestedThreadCount();
	const uint BATCH_POOL = 2*ThreadCount + 4;
	const uint MAX_BATCH_SEQS = 1024;
	const uint64 MAX_BATCH_BYTES = 1024*1024;

	FASTASeqSource SS;
	SS.Open(InputFileName);
	const uint64 FileSize = GetStdioFileSize64(SS.m_LR.m_f);
	SeqInfo *SI = ObjMgr::GetSeqInfo();

	vector<PipeBatch> Batches(BATCH_POOL);
	BatchQueue FreeQ;
	BatchQueue FullQ;
	BatchQueue DoneQ;
	for (uint i = 0; i < BATCH_POOL; ++i)
		FreeQ.Push(&Batches[i]);

	ProgressStep(0, 1000, "Processing");

	thread Reader([&]()
		{
		for (;;)
			{
			PipeBatch *B = FreeQ.Pop();
			B->Count = 0;
			uint64 Bytes = 0;
			while (B->Count < MAX_BATCH_SEQS && Bytes < MAX_BATCH_BYTES)
				{
				if (!SS.GetNext(SI))
					break;
				if (B->Count == SIZE(B->Seqs))
					B->Seqs.resize(B->Count + 1);
				PipeSeq &S = B->Seqs[B->Count++];
				S.Label.assign(SI->m_Label);
				S.Seq.assign((const char *) SI->m_Seq, SI->m_L);
				Bytes += SI->m_L;
				}
			if (B->Count == 0)
				{
				FreeQ.Push(B);
				FullQ.Push(0);
				return;
				}
			B->FilePos = GetStdioFilePos64(SS.m_LR.m_f);
			FullQ.Push(B);
			}
		});

	thread Writer([&]()
		{
		uint64 SeqCount = 0;
		for (;;)
			{
			PipeBatch *B = DoneQ.Pop();
			if (B == 0)
				{
				ProgressStep(999, 1000, "Processing (%s seqs)",
				  Int64ToStr(SeqCount));
				return;
				}
			for (uint i = 0; i < B->Count; ++i)
				for (uint k = 0; k < PIPE_OUTS; ++k)
					{
					const string &s = B->Outs[i].Str[k];
					if (Files[k] != 0 && !s.empty())
						WriteStdioFile64(Files[k], s.data(), s.size());
					}
			SeqCount += B->Count;
			uint Mills = 1;
			if (FileSize > 0)
				Mills = uint((1000.0*B->FilePos)/double(FileSize));
			if (Mills == 0)
				Mills = 1;
			if (Mills >= 999)
				Mills = 998;
			ProgressStep(Mills, 1000, "Processing (%s seqs)",
			  Int64ToStr(SeqCount));
			FreeQ.Push(B);
			}
		});

	vector<Translator> Ts(ThreadCount);
	for (;;)
		{
		PipeBatch *B = FullQ.Pop();
		if (B == 0)
			break;
		if (SIZE(B->Outs) < B->Count)
			B->Outs.resize(B->Count);
		const int n = int(B->Count);
#pragma omp parallel for schedule(dynamic, 4) num_threads(ThreadCount)
		for (int i = 0; i < n; ++i)
			{
			PipeOut &O = B->Outs[i];
			for (uint k = 0; k < PIPE_OUTS; ++k)
				O.Str[k].clear();
			Fn(B->Seqs[i], Ts[omp_get_thread_num()], O);
			}
		DoneQ.Push(B);
		}
	DoneQ.Push(0);
	Reader.join();
	Writer.join();
	}

static bool KeepEndless(Translator &T, bool SingleEndless, bool DoubleEndless)
	{
	if (!SingleEndless && !DoubleEndless)
		return true;
	bool PlusHasEndless = false;
	bool MinusHasEndless = false;
	T.HasEndlessFrame(PlusHasEndless, MinusHasEndless);
	if (!PlusHasEndless && !MinusHasEndless)
		return false;
	if (DoubleEndless && (!PlusHasEndless || !MinusHasEndless))
		return false;
	if (SingleEndless && (PlusHasEndless && MinusHasEndless))
		return false;
	return true;
	}

void RunTranslate(const string &InputFileName)
	{
	const string &OutputFileName = opt(output);

	if (optset_aaout)
		Die("Use -output for aa seqs");

	FILE *fOut = CreateStdioFile(OutputFileName);
	FILE *fNtOut = CreateStdioFile(opt(ntout));

	bool Circular = opt(circular);
	bool SingleEndless = opt(single_endless);
	bool DoubleEndless = opt(double_endless);
	asserta(!(SingleEndless && DoubleEndless));
	if (SingleEndless || DoubleEndless)
		Circular = true;
	const uint RowLen = opt(fasta_cols);

	vector<int> Frames;
	GetFrames(Frames);

	FILE *Files[PIPE_OUTS] = { fOut, 0, 0, 0 };
	RunPipeline(InputFileName, Files,
	  [&](const PipeSeq &S, Translator &T, PipeOut &Out)
		{
		const uint QL = SIZE(S.Seq);
		T.SetSeq((const byte *) S.Seq.c_str(), QL, Circular);
		if (!KeepEndless(T, SingleEndless, DoubleEndless))
			return;

		string AaStr;
		string OutLabel;
		for (uint k = 0; k < SIZE(Frames); ++k)
			{
			int Frame = Frames[k];
			if (!T.ValidFrame(Frame))
				continue;

			T.SetFrame(Frame);
			T.GetAaStr(AaStr);
			OutLabel = S.Label;
			Psa(OutLabel, " frame%+d", Frame);
			SeqToFastaStr(Out.Str[0], AaStr.c_str(), SIZE(AaStr), OutLabel,
			  RowLen);
			}
		});

	CloseStdioFile(fOut);
	CloseStdioFile(fNtOut);
	}

void RunGetOrfs(const string &InputFileName, bool DefaultCircular)
	{
	if (optset_aaout)
		Die("Use -output for aa seqs");

	bool SingleEndless = opt(single_endless);
	bool DoubleEndless = opt(double_endless);
	asserta(!(SingleEndless && DoubleEndless));

	if (opt(circular) && opt(linear))
		Die("-circular and -linear are incompatible");
	if ((SingleEndless || DoubleEndless) && opt(linear))
		Die("-linear cannot be combined with -single_endless or -double_endless");
	if (opt(longest_orf) && opt(longest_orf_per_strand))
		Die("-longest_orf and -longest_orf_per_strand are incompatible");

	bool Circular = DefaultCircular;
	if (optset_circular)
		Circular = true;
	if (opt(linear))
		Circular = false;
	if (SingleEndless || DoubleEndless)
		Circular = true;

	const bool PlusOnly = opt(plus_only);
	const bool MinusOnly = opt(minus_only);
	const bool LongestOrf = opt(longest_orf);
	const bool LongestPerStrand = opt(longest_orf_per_strand);
	const uint MinCodonCount = opt(mincodons);
	const double MaxOrfNPct = opt(maxorfnpct);
	const uint RowLen = opt(fasta_cols);
	if (optset_orfstyle)
		opt(orfstyle);

	string Sep = " ";
	if (optset_sep)
		Sep = opt(sep);

	uint AlnCols = 100;
	if (optset_fasta_cols)
		AlnCols = opt(fasta_cols);

	FILE *fAa = CreateStdioFile(opt(output));
	FILE *fNt = CreateStdioFile(opt(ntout));
	FILE *fFev = CreateStdioFile(opt(fevout));
	FILE *fAln = CreateStdioFile(opt(alnout));

	vector<int> Frames;
	GetFrames(Frames);

	const bool WantAa = (fAa != 0);
	const bool WantNt = (fNt != 0);
	const bool WantFev = (fFev != 0);
	const bool WantAln = (fAln != 0);
	const bool EndlessOnly = (SingleEndless || DoubleEndless);

	FILE *Files[PIPE_OUTS] = { fAa, fNt, fFev, fAln };
	RunPipeline(InputFileName, Files,
	  [&](const PipeSeq &S, Translator &T, PipeOut &Out)
		{
		string &AaOut = Out.Str[0];
		string &NtOut = Out.Str[1];
		string &FevOut = Out.Str[2];
		string &AlnOut = Out.Str[3];

		const byte *Q = (const byte *) S.Seq.c_str();
		const uint QL = SIZE(S.Seq);
		const string &Label = S.Label;

		T.SetSeq(Q, QL, Circular);
		if (!KeepEndless(T, SingleEndless, DoubleEndless))
			return;

		if (WantFev && !LongestOrf && !LongestPerStrand)
			{
			string FevStr;
			GetFevStr(Q, QL, Circular, Frames, MinCodonCount, MaxOrfNPct,
			  PlusOnly, MinusOnly, FevStr);
			if (FevStr != "")
				FevOut += Label + "\t" + FevStr + "\n";
			}

		if (!(WantAa || WantNt || WantAln || LongestOrf || LongestPerStrand))
			return;

		vector<OrfHit> Hits;
		uint OrfIndex = 0;
		for (uint k = 0; k < SIZE(Frames); ++k)
			{
			int Frame = Frames[k];
			if (!T.ValidFrame(Frame))
				continue;

			T.SetFrame(Frame);
			T.SetOrfs(MinCodonCount);
			AppendFrameOrfs(T, Label, Sep, OrfIndex, EndlessOnly, MaxOrfNPct,
			  PlusOnly, MinusOnly, WantAa, WantNt, WantAln, Hits);
			}
		if (LongestOrf)
			KeepLongestOrf(Hits);
		else if (LongestPerStrand)
			KeepLongestOrfPerStrand(Hits);
		for (uint i = 0; i < SIZE(Hits); ++i)
			{
			if (WantAa)
				SeqToFastaStr(AaOut, Hits[i].AaSeq.c_str(),
				  SIZE(Hits[i].AaSeq), Hits[i].Label, RowLen);
			if (WantNt)
				SeqToFastaStr(NtOut, Hits[i].NtSeq.c_str(),
				  SIZE(Hits[i].NtSeq), Hits[i].Label, RowLen);
			}
		if (WantAln)
			AlnoutToStr(AlnOut, S.Seq.c_str(), QL, Label, Hits, AlnCols);
		if (LongestOrf && WantFev && SIZE(Hits) > 0)
			{
			uint OrfLength = Hits[0].AaLength;
			double Pct = (100.0*OrfLength)/double(QL);
			string FevStr;
			Ps(FevStr, "maxorf=%u/%.1f", OrfLength, Pct);
			FevOut += Label + "\t" + FevStr + "\n";
			}
		if (LongestPerStrand && WantFev && SIZE(Hits) > 0)
			{
			string FevStr;
			for (uint i = 0; i < SIZE(Hits); ++i)
				{
				uint OrfLength = Hits[i].AaLength;
				double Pct = (100.0*OrfLength)/double(QL);
				Psa(FevStr, "%smaxorf_%s=%u/%.1f",
				  i == 0 ? "" : "\t",
				  Hits[i].Frame > 0 ? "plus" : "minus", OrfLength, Pct);
				}
			FevOut += Label + "\t" + FevStr + "\n";
			}
		});

	CloseStdioFile(fAa);
	CloseStdioFile(fNt);
	CloseStdioFile(fFev);
	CloseStdioFile(fAln);
	}

void cmd_translate()
	{
	RunTranslate(opt(translate));
	}

void cmd_getorfs()
	{
	RunGetOrfs(opt(getorfs), false);
	}
