#include "myutils.h"
#include "translator.h"
#include "alpha.h"

// Same as TranslateCodon, inlined, with the active code table passed in.
static inline byte TranslateCodonFast(const byte *Table, byte b1, byte b2,
  byte b3)
	{
	if (b1 == '-' && b2 == '-' && b3 == '-')
		return '-';
	uint i1 = g_CharToLetterNucleo[b1];
	uint i2 = g_CharToLetterNucleo[b2];
	uint i3 = g_CharToLetterNucleo[b3];
	if (i1 == INVALID_LETTER || i2 == INVALID_LETTER || i3 == INVALID_LETTER)
		return 'X';
	return Table[i1*16 + i2*4 + i3];
	}

bool Translator::ValidFrame(int Frame) const
	{
	if (m_Circular && m_NtL%3 != 0)
		return Frame == +1 || Frame == -1;

	switch (Frame)
		{
	case -3: case -2: case -1: case +1: case +2: case +3:
		return true;
		}
	return false;
	}

void Translator::SetSeq(const byte *NtSeq, uint NtL, bool Circular)
	{
	m_NtSeq = NtSeq;
	m_NtL = NtL;
	m_Circular = Circular;
	m_AaCacheValid = false;
	SetFrame(1);
	}

void Translator::SetStr(const string &NtStr, bool Circular)
	{
	uint NtL = SIZE(NtStr);
	SetSeq((const byte *) NtStr.c_str(), NtL, Circular);
	}

// Nt position of first base in frame.
// Range is 0 .. (L-1)
uint Translator::CalcFirstNtPos(int Frame) const
	{
	if (Frame > 0)
		return uint(Frame-1);
	else
		{
		uint uFrame = uint(-Frame);
		return uint(m_NtL - uFrame);
		}
	}

uint Translator::CalcLastNtPos(int Frame) const
	{
	uint FirstNtPos = CalcFirstNtPos(Frame);
	uint CodonCount = CalcCodonCount(Frame);
	if (Frame > 0)
		{
		uint LastNtPos = FirstNtPos + 3*CodonCount - 1;
		asserta(LastNtPos < m_NtL);
		return LastNtPos;
		}
	else
		{
		uint n = 3*CodonCount - 1;
		asserta(FirstNtPos >= n);
		uint LastNtPos = FirstNtPos - n;
		return LastNtPos;
		}
	}

uint Translator::CalcCodonCount(int Frame) const
	{
	if (m_Circular)
		{
		if (m_NtL%3 == 0)
			return m_NtL/3;
		else
			return m_NtL;
		}

	uint n = uint(abs(Frame) - 1);
	if (m_NtL < n + 3)
		return 0;
	uint N = (m_NtL - n)/3;
	return N;
	}

uint Translator::GetNtPos(uint AAPos, uint BaseNr) const
	{
	asserta(BaseNr < 3);
	uint n = 3*AAPos + BaseNr;
	if (m_Frame > 0)
		{
		uint NtPos = m_FirstNtPos + n;
		if (m_Circular)
			NtPos = NtPos%m_NtL;
		else
			asserta(NtPos < m_NtL);
		return NtPos;
		}
	else
		{
		if (m_Circular)
			{
			uint FirstNtPos = m_FirstNtPos;
			while (FirstNtPos < n)
				FirstNtPos += m_NtL;
			uint NtPos = FirstNtPos - n;
			return NtPos;
			}
		else
			{
			asserta(m_FirstNtPos >= n);
			uint NtPos = m_FirstNtPos - n;
			return NtPos;
			}
		}
	}

void Translator::GetCodonStr(uint AAPos, string &Codon) const
	{
	Codon.clear();
	Codon += (char) GetNt(AAPos, 0);
	Codon += (char) GetNt(AAPos, 1);
	Codon += (char) GetNt(AAPos, 2);
	}

// Same result as TranslateCodon(GetNt(i,0), GetNt(i,1), GetNt(i,2)) for
// every codon i of the current frame, computed in one pass.
void Translator::FillAaCache() const
	{
	asserta(m_Frame != 0 && m_CodonCount != UINT_MAX);
	const uint NtL = m_NtL;
	const uint CodonCount = m_CodonCount;
	const byte *Seq = m_NtSeq;
	const byte *Table = GetActiveCodonIntToAACharUpper();
	m_AaCache.resize(CodonCount);
	char *Aa = (CodonCount == 0 ? 0 : &m_AaCache[0]);

// Linear frames: check once that every codon lies inside the sequence
// (GetNtPos asserts the same per base). Circular frames wrap.
	if (!m_Circular && CodonCount > 0)
		{
		uint64 Span = 3*uint64(CodonCount);
		if (m_Frame > 0)
			asserta(uint64(m_FirstNtPos) + Span <= uint64(NtL));
		else
			asserta(uint64(m_FirstNtPos) + 1 >= Span && m_FirstNtPos < NtL);
		}
	uint Pos = m_FirstNtPos;
	if (m_Frame > 0)
		{
		for (uint i = 0; i < CodonCount; ++i)
			{
			byte c[3];
			for (uint k = 0; k < 3; ++k)
				{
				c[k] = Seq[Pos];
				if (++Pos == NtL)
					Pos = 0;
				}
			Aa[i] = (char) TranslateCodonFast(Table, c[0], c[1], c[2]);
			}
		}
	else
		{
		for (uint i = 0; i < CodonCount; ++i)
			{
			byte c[3];
			for (uint k = 0; k < 3; ++k)
				{
				c[k] = g_CharToCompChar[Seq[Pos]];
				Pos = (Pos == 0 ? NtL - 1 : Pos - 1);
				}
			Aa[i] = (char) TranslateCodonFast(Table, c[0], c[1], c[2]);
			}
		}
	m_AaCacheValid = true;
	}

// A circular frame repeats with period m_CodonCount codons: NtL/3 when
// NtL%3 == 0, otherwise NtL (3 and NtL are coprime).
byte Translator::GetAa(uint AAPos) const
	{
	if (!m_AaCacheValid)
		FillAaCache();
	if (AAPos >= m_CodonCount)
		{
		asserta(m_Circular && m_CodonCount > 0);
		AAPos %= m_CodonCount;
		}
	return (byte) m_AaCache[AAPos];
	}

byte Translator::GetNt(uint AAPos, uint BaseNr) const
	{
	asserta(BaseNr < 3);
	uint NtPos = GetNtPos(AAPos, BaseNr);
	if (m_Frame > 0)
		return m_NtSeq[NtPos];
	else
		{
		byte c = m_NtSeq[NtPos];
		byte cc = g_CharToCompChar[c];
		return cc;
		}
	}

void Translator::SetFrame(int Frame, bool DoSetOrfs)
	{
	asserta(ValidFrame(Frame));
	m_Frame = Frame;
	m_FirstNtPos = CalcFirstNtPos(Frame);
	m_CodonCount = CalcCodonCount(Frame);
	m_AaCacheValid = false;
	if (DoSetOrfs)
		{
		uint MinCodonCount = 30;
		if (optset_mincodons)
			MinCodonCount = opt(mincodons);
		SetOrfs(MinCodonCount);
		}
	}

void Translator::GetAaStr(string &AaStr) const
	{
	asserta(m_Frame != 0 && m_CodonCount != UINT_MAX);
	if (!m_AaCacheValid)
		FillAaCache();
	AaStr = m_AaCache;
	}

void Translator::GetNtStr(string &NtStr) const
	{
	NtStr.clear();
	asserta(m_Frame != 0 && m_CodonCount != UINT_MAX);
	for (uint AAPos = 0; AAPos < m_CodonCount; ++AAPos)
		{
		for (uint k = 0; k < 3; ++k)
			{
			char nt = GetNt(AAPos, k);
			NtStr += nt;
			}
		}
	}

bool Translator::IsStop(uint AaPos) const
	{
	char aa = GetAa(AaPos);
	return aa == '*';
	}

bool Translator::IsMet(uint AaPos) const
	{
	char aa = GetAa(AaPos);
	return aa == 'M';
	}

void Translator::GetNtSubStr(uint AaStart, uint AaLength, string &NtStr) const
	{
	NtStr.clear();
	for (uint Offset = 0; Offset < AaLength; ++Offset)
		{
		for (uint BaseNr = 0; BaseNr < 3; ++BaseNr)
			NtStr += GetNt(AaStart + Offset, BaseNr);
		}
	}

void Translator::GetAaSubStr(uint AaStart, uint AaLength, string &AaStr) const
	{
	AaStr.clear();
	for (uint Offset = 0; Offset < AaLength; ++Offset)
		{
		char aa = GetAa(AaStart + Offset);
		AaStr += aa;
		}
	}

// Circular frame: an ORF that ends at the first stop and starts in the
// head of the sequence is the end part of the ORF that starts in the tail
// and wraps across the origin to that stop. Call this when the wrapped ORF
// exists. The head ORF, if any, is the first one pushed (it ends at the
// first stop), so only index 0 is checked.
static void EraseHeadOrf(Translator &T, uint FirstStop, bool IncludeStop)
	{
	if (T.m_OrfAaStarts.empty() || !T.m_OrfHasStops[0])
		return;
	uint End = T.m_OrfAaStarts[0] + T.m_OrfAaLengths[0];
	if (IncludeStop)
		--End;
	if (End != FirstStop)
		return;
	T.m_OrfAaStarts.erase(T.m_OrfAaStarts.begin());
	T.m_OrfAaLengths.erase(T.m_OrfAaLengths.begin());
	T.m_OrfHasStops.erase(T.m_OrfHasStops.begin());
	T.m_OrfHasMets.erase(T.m_OrfHasMets.begin());
	T.m_OrfEndless.erase(T.m_OrfEndless.begin());
	}

static void PushOrf(Translator &T, uint Start, uint AaLength, bool HasStop,
  bool HasMet, bool Endless)
	{
	if (Start == UINT_MAX || AaLength == 0)
		return;
	if (AaLength < T.m_OrfMinCodonCount)
		return;
	T.m_OrfAaStarts.push_back(Start);
	T.m_OrfAaLengths.push_back(AaLength);
	T.m_OrfHasStops.push_back(HasStop);
	T.m_OrfHasMets.push_back(HasMet);
	T.m_OrfEndless.push_back(Endless);
	}

// -orfstyle, used only when the option is set. Bits match USEARCH:
//   1  ORF may start at the first codon of the frame
//   2  ORF may start on the codon immediately after a stop
//   4  a linear ORF may end on the last codon of the frame
//   8  the terminal stop codon is part of the ORF
// Omitting -orfstyle does not select the stored default of 5.
// A circular open tail is closed at the next stop across the origin.
// A circular frame with no stop is still one endless ORF.
static void SetOrfsStyle(Translator &T, unsigned Style)
	{
	bool StartAtSeqStart = (Style & 1) != 0;
	bool StartAfterStop = (Style & 2) != 0;
	bool EndAtSeqEnd = (Style & 4) != 0;
	bool IncludeStop = (Style & 8) != 0;

	uint MetCount = 0;
	uint FirstMet = UINT_MAX;
	uint StopCount = 0;
	for (uint AaPos = 0; AaPos < T.m_CodonCount; ++AaPos)
		{
		if (T.IsStop(AaPos))
			++StopCount;
		else if (T.IsMet(AaPos))
			{
			++MetCount;
			if (FirstMet == UINT_MAX)
				FirstMet = AaPos;
			}
		}

	if (StopCount == 0)
		{
		if (T.m_Circular)
			{
			uint StartPos = 0;
			bool HasMet = (MetCount > 0);
			if (HasMet && !StartAtSeqStart)
				StartPos = FirstMet;
			PushOrf(T, StartPos, T.m_CodonCount, false, HasMet, true);
			}
		else if (EndAtSeqEnd)
			{
			uint StartPos = UINT_MAX;
			if (StartAtSeqStart)
				StartPos = 0;
			else if (FirstMet != UINT_MAX)
				StartPos = FirstMet;
			if (StartPos != UINT_MAX)
				{
				uint AaLength = T.m_CodonCount - StartPos;
				PushOrf(T, StartPos, AaLength, false, T.IsMet(StartPos), false);
				}
			}
		return;
		}

// In a circular frame, if the last codon is a stop then codon 0 is the codon
// after a stop.
	bool InOrf = StartAtSeqStart;
	if (T.m_Circular)
		{
		bool LastIsStop = T.IsStop(T.m_CodonCount - 1);
		if (StartAfterStop && LastIsStop)
			InOrf = true;
	// The codons before this stop are at the end of the frame, so an ORF
	// cannot start at codon 0 and be only the stop.
		else if (T.IsStop(0) && !LastIsStop)
			InOrf = false;
		}
	uint Start = 0;
	uint FirstStop = UINT_MAX;
	for (uint Pos = 0; Pos < T.m_CodonCount; ++Pos)
		{
		if (T.IsStop(Pos))
			{
			if (FirstStop == UINT_MAX)
				FirstStop = Pos;
			if (InOrf)
				{
				asserta(Pos >= Start);
				uint AaLength = Pos - Start;
				if (IncludeStop)
					++AaLength;
				PushOrf(T, Start, AaLength, true, T.IsMet(Start), false);
				}
			if (StartAfterStop)
				{
				InOrf = true;
				Start = Pos + 1;
				}
			else
				InOrf = false;
			}
		else if (!InOrf && T.IsMet(Pos))
			{
			InOrf = true;
			Start = Pos;
			}
		}

	if (!InOrf)
		return;

	if (T.m_Circular)
		{
		asserta(FirstStop != UINT_MAX);
		if (Start < T.m_CodonCount)
			{
			EraseHeadOrf(T, FirstStop, IncludeStop);
			uint AaLength = (T.m_CodonCount - Start) + FirstStop;
			if (IncludeStop)
				++AaLength;
			PushOrf(T, Start, AaLength, true, T.IsMet(Start), false);
			}
		}
	else if (EndAtSeqEnd && Start < T.m_CodonCount)
		{
		uint AaLength = T.m_CodonCount - Start;
		PushOrf(T, Start, AaLength, false, T.IsMet(Start), false);
		}
	}

void Translator::SetOrfs(uint MinCodonCount)
	{
	m_OrfMinCodonCount = MinCodonCount;

	m_OrfAaStarts.clear();
	m_OrfAaLengths.clear();
	m_OrfHasStops.clear();
	m_OrfHasMets.clear();
	m_OrfEndless.clear();

	if (m_CodonCount == 0)
		return;

	if (optset_orfstyle)
		{
	// opt() writes a flag, avoid that when called by several threads.
		uint Style = (optused_orfstyle ? opt_orfstyle : opt(orfstyle));
		SetOrfsStyle(*this, Style);
		ValidateOrfs();
		return;
		}

	vector<uint> PosVec;
	vector<uint> IsMetVec;
	uint StopCount = 0;
	uint MetCount = 0;
	for (uint AaPos = 0; AaPos < m_CodonCount; ++AaPos)
		{
		if (IsMet(AaPos))
			{
			++MetCount;
			PosVec.push_back(AaPos);
			IsMetVec.push_back(true);
			}
		else if (IsStop(AaPos))
			{
			++StopCount;
			PosVec.push_back(AaPos);
			IsMetVec.push_back(false);
			}
		}

	if (StopCount == 0)
		{
	// No stop in this frame. A linear ORF runs from the first methionine
	// (position 0 when there is none) to the end of the sequence. A circular
	// frame is one endless ORF of m_CodonCount codons, starting at the first
	// methionine when there is one. GetAa wraps, so that length includes the
	// prefix before the methionine.
		uint StartPos = 0;
		bool HasMet = (MetCount > 0);
		if (HasMet)
			StartPos = PosVec[0];
		uint AaLength = m_CodonCount - StartPos;
		if (m_Circular)
			AaLength = m_CodonCount;
		if (AaLength >= MinCodonCount)
			{
			m_OrfAaStarts.push_back(StartPos);
			m_OrfAaLengths.push_back(AaLength);
			m_OrfHasStops.push_back(false);
			m_OrfHasMets.push_back(HasMet);
			m_OrfEndless.push_back(m_Circular);
			if (m_Circular)
				ValidateOrfs();
			}
		return;
		}

	uint MetPos = UINT_MAX;
	uint FirstStopPos = UINT_MAX;
	const uint N = SIZE(PosVec);
	for (uint i = 0; i < N; ++i)
		{
		uint Pos = PosVec[i];
		bool IsMet = IsMetVec[i];
		if (IsMet)
			{
			if (MetPos == UINT_MAX)
				MetPos = Pos;
			}
		else
			{
			if (FirstStopPos == UINT_MAX)
				FirstStopPos = Pos;
			if (MetPos != UINT_MAX)
				{
				uint AaLength = Pos - MetPos;
				if (AaLength >= MinCodonCount)
					{
					m_OrfAaStarts.push_back(MetPos);
					m_OrfAaLengths.push_back(AaLength);
					m_OrfHasStops.push_back(true);
					m_OrfHasMets.push_back(true);
					m_OrfEndless.push_back(false);
					}
				}
			MetPos = UINT_MAX;
			}
		}

	if (m_Circular)
		{
	// Circular: an M after the last stop starts an ORF that wraps across
	// the origin to the first stop. MetPos is the first such M, so the
	// ORF is maximal.
		if (FirstStopPos != UINT_MAX && MetPos != UINT_MAX)
			{
			EraseHeadOrf(*this, FirstStopPos, false);
			uint AaLength_Start = FirstStopPos;
			uint AaLength_End = m_CodonCount - MetPos;
			uint AaLength = AaLength_Start + AaLength_End;
			if (AaLength >= MinCodonCount)
				{
				m_OrfAaStarts.push_back(MetPos);
				m_OrfAaLengths.push_back(AaLength);
				m_OrfHasStops.push_back(true);
				m_OrfHasMets.push_back(true);
				m_OrfEndless.push_back(false);
				}
			}
		}

	ValidateOrfs();
	}

void Translator::ValidateOrf(uint OrfIndex) const
	{
	uint AaStart = m_OrfAaStarts[OrfIndex];
	uint AaLength = m_OrfAaLengths[OrfIndex];
	bool HasStop = m_OrfHasStops[OrfIndex];
	bool HasMet = m_OrfHasMets[OrfIndex];
	bool Endless = m_OrfEndless[OrfIndex];

	asserta(AaLength >= m_OrfMinCodonCount);

	if (HasMet)
		{
		bool Found = false;
		for (uint Off = 0; Off < AaLength; ++Off)
			{
			if (IsMet(AaStart + Off))
				{
				Found = true;
				break;
				}
			}
		asserta(Found);
		}

	if (HasStop)
		{
	// Bit 8 makes the stop the last codon. Otherwise it is the next codon.
		bool StopAtEnd = (AaLength > 0 && IsStop(AaStart + AaLength - 1));
		if (!StopAtEnd)
			asserta(IsStop(AaStart + AaLength));
		}
	else if (Endless)
		asserta(m_Circular);
	else
		asserta(!m_Circular);

	uint NtStart = GetNtPos(AaStart, 0);
	uint NtEnd = GetNtPos(AaStart + AaLength - 1, 2);
	if (!m_Circular)
		{
		if (m_Frame > 0)
			{
			asserta(NtEnd == NtStart + 3*AaLength - 1);
			asserta(NtStart < NtEnd);
			}
		else
			{
			asserta(NtStart == NtEnd + 3*AaLength - 1);
			assert(NtStart > NtEnd);
			}
		}
	}

void Translator::ValidateOrfs() const
	{
	const uint OrfCount = SIZE(m_OrfAaStarts);
	asserta(SIZE(m_OrfAaLengths) == OrfCount);
	asserta(SIZE(m_OrfHasStops) == OrfCount);
	asserta(SIZE(m_OrfHasMets) == OrfCount);
	asserta(SIZE(m_OrfEndless) == OrfCount);

	for (uint i = 0; i < OrfCount; ++i)
		ValidateOrf(i);
	}

void Translator::GetLongestOrf(int &Frame, uint &OrfIndex)
	{
	Frame = 0;
	OrfIndex = UINT_MAX;

	vector<int> Frames;
	GetFrames(Frames);
	const uint N = SIZE(Frames);
	uint MaxLen = 0;
	for (uint i = 0; i < N; ++i)
		{
		SetFrame(Frames[i], true);
		const uint N = SIZE(m_OrfAaLengths);
		for (uint j = 0; j < N; ++j)
			{
			uint Len = m_OrfAaLengths[j];
			if (Len >  MaxLen)
				{
				MaxLen = Len;
				OrfIndex = j;
				Frame = Frames[i];
				}
			}
		}
	}

uint Translator::GetMaxOrfLength() const
	{
	uint MaxLen = 0;
	const uint N = SIZE(m_OrfAaLengths);
	for (uint i = 0; i < N; ++i)
		MaxLen = max(m_OrfAaLengths[i], MaxLen);
	return MaxLen;
	}

// True if more than MaxPct percent of the nucleotides in codons
// AaStart..AaStart+AaLength-1 of the current frame are N.
bool Translator::NPctExceeds(uint AaStart, uint AaLength, double MaxPct) const
	{
	uint NCount = 0;
	for (uint i = 0; i < AaLength; ++i)
		for (uint b = 0; b < 3; ++b)
			{
			byte c = GetNt(AaStart + i, b);
			if (c == 'N' || c == 'n')
				++NCount;
			}
// No division, so that a value exactly at the limit is not rounded over it.
	return 100.0*NCount > MaxPct*(3.0*AaLength);
	}

bool Translator::CurrentFrameHasMet() const
	{
	bool HasMet = false;
	for (uint AaPos = 0; AaPos < m_CodonCount; ++AaPos)
		{
		char aa = GetAa(AaPos);
		if (aa == 'M')
			return true;
		}
	return false;
	}

bool Translator::CurrentFrameIsEndless() const
	{
// A linear sequence can be too short to have a codon in this frame.
	if (m_CodonCount == 0)
		return false;
	for (uint AaPos = 0; AaPos < m_CodonCount; ++AaPos)
		{
		if (IsStop(AaPos))
			return false;
		}
	return true;
	}

void Translator::GetFrames(vector<int> &Frames) const
	{
	Frames.clear();
	if (ValidFrame(1)) Frames.push_back(1);
	if (ValidFrame(2)) Frames.push_back(2);
	if (ValidFrame(3)) Frames.push_back(3);
	if (ValidFrame(-1)) Frames.push_back(-1);
	if (ValidFrame(-2)) Frames.push_back(-2);
	if (ValidFrame(-3)) Frames.push_back(-3);
	}

void Translator::GetEndlessFrames2(int &PlusFrame, int &MinusFrame)
	{
	PlusFrame = 0;
	MinusFrame = 0;
	vector<int> Frames;
	GetFrames(Frames);
	for (uint k = 0; k < SIZE(Frames); ++k)
		{
		int Frame = Frames[k];
		SetFrame(Frame);
		if (CurrentFrameIsEndless() && CurrentFrameHasMet())
			{
			if (Frame > 0)
				PlusFrame = Frame;
			else
				MinusFrame = Frame;
			}
		}
	}

void Translator::GetEndlessFrames(vector<int> &EndlessFrames,
  vector<bool> &HasMets)
	{
	EndlessFrames.clear();
	vector<int> Frames;
	GetFrames(Frames);
	for (uint k = 0; k < SIZE(Frames); ++k)
		{
		int Frame = Frames[k];
		SetFrame(Frame);
		if (CurrentFrameIsEndless())
			{
			bool HasMet = CurrentFrameHasMet();
			EndlessFrames.push_back(Frame);
			HasMets.push_back(HasMet);
			}
		}
	}

void Translator::HasEndlessFrame(bool &Plus, bool &Minus)
	{
	Plus = false;
	Minus = false;

	vector<int> Frames;
	GetFrames(Frames);
	for (uint k = 0; k < SIZE(Frames); ++k)
		{
		int Frame = Frames[k];
		SetFrame(Frame);
		if (CurrentFrameIsEndless())
			{
			if (Frame > 0)
				Plus = true;
			else
				Minus = true;
			}
		}
	}

void Translator::PrettyPrint(FILE *f) const
	{
	if (f == 0)
		return;

	Pf(f, "\n");
	Pf(f, "Frame %+d\n", m_Frame);

	string NtStr, AaStr;
	GetAaStr(AaStr);

	const uint CodonCount = SIZE(AaStr);

	string AaRow;
	string NtRow;
	string CoordRow;

	for (uint AaPos = 0; AaPos < CodonCount; ++AaPos)
		{
		uint NtPos = GetNtPos(AaPos, 0);
		string s;
		Ps(s, "%4u", NtPos);
		CoordRow += s;

		AaRow += "   ";
		AaRow += AaStr[AaPos];

		NtRow += ' ';

		string CodonStr;
		GetCodonStr(AaPos, CodonStr);

		NtRow += CodonStr;
		}
	Pf(f, "%s\n", CoordRow.c_str());
	Pf(f, "%s\n", AaRow.c_str());
	Pf(f, "%s\n", NtRow.c_str());
	}
