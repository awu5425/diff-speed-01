// Fast exact drop-in for makefun-diff 1.0.0 (MIT, LICENSE).

const FORMAT = 'makefun-diff/1';
const CONTEXT = 3;
const KEEP = 0;
const DELETE = 1;
const INSERT = 2;

const U16_SENTINEL = 0xffff;
const INITIAL_TRACE_LEN = 1 << 23; // 8M entries = 16 MiB for Uint16Array
let sharedTrace16 = new Uint16Array(INITIAL_TRACE_LEN);

/** Compute an exact upper bound U on the middle edit distance via unique-line LIS anchors. */
function computeUpperBound(oldIds, midOldLen, newIds, midNewLen, nextId) {
  const oldCnt = new Int32Array(nextId);
  const oldPos = new Int32Array(nextId);
  for (let i = 0; i < midOldLen; i++) {
    const id = oldIds[i];
    if (id >= 0) {
      oldCnt[id]++;
      oldPos[id] = i;
    }
  }

  const newCnt = new Int32Array(nextId);
  const anchOld = [];
  const anchNew = [];
  for (let j = 0; j < midNewLen; j++) {
    const id = newIds[j];
    if (id >= 0 && oldCnt[id] === 1) {
      if (++newCnt[id] === 1) {
        anchOld.push(oldPos[id]);
        anchNew.push(j);
      }
    }
  }

  const K = anchOld.length;
  if (K === 0) return midOldLen + midNewLen;

  const tailsVal = new Int32Array(K);
  const tailsIdx = new Int32Array(K);
  const parent = new Int32Array(K);
  let len = 0;
  for (let i = 0; i < K; i++) {
    if (newCnt[newIds[anchNew[i]]] !== 1) continue;
    const v = anchOld[i];
    if (len === 0 || v > tailsVal[len - 1]) {
      parent[i] = len > 0 ? tailsIdx[len - 1] : -1;
      tailsVal[len] = v;
      tailsIdx[len] = i;
      len++;
    } else {
      let lo = 0;
      let hi = len - 1;
      while (lo < hi) {
        const mid = (lo + hi) >>> 1;
        if (tailsVal[mid] < v) lo = mid + 1;
        else hi = mid;
      }
      parent[i] = lo > 0 ? tailsIdx[lo - 1] : -1;
      tailsVal[lo] = v;
      tailsIdx[lo] = i;
    }
  }

  if (len === 0) return midOldLen + midNewLen;

  const lisOld = new Int32Array(len);
  const lisNew = new Int32Array(len);
  let cur = tailsIdx[len - 1];
  for (let i = len - 1; i >= 0; i--) {
    lisOld[i] = anchOld[cur];
    lisNew[i] = anchNew[cur];
    cur = parent[cur];
  }

  let U = 0;
  let prevA = 0;
  let prevB = 0;
  for (let r = 0; r <= len; r++) {
    const endA = r < len ? lisOld[r] : midOldLen;
    const endB = r < len ? lisNew[r] : midNewLen;
    let a = prevA;
    let b = prevB;
    let ea = endA;
    let eb = endB;
    while (a < ea && b < eb && oldIds[a] === newIds[b]) {
      a++;
      b++;
    }
    while (a < ea && b < eb && oldIds[ea - 1] === newIds[eb - 1]) {
      ea--;
      eb--;
    }
    U += (ea - a) + (eb - b);
    prevA = endA + 1;
    prevB = endB + 1;
  }
  return U;
}

/** Run U-bounded Myers forward search storing frontier x positions in a flat trace array. */
function myersForward(oldIds, midOldLen, newIds, midNewLen, U, trace, sentinel, growTrace) {
  const targetK = midOldLen - midNewLen;
  const dOffsets = new Int32Array(U + 2);
  const dJStarts = new Int32Array(U + 2);

  let x0 = 0;
  while (oldIds[x0] === newIds[x0]) x0++;
  trace[0] = x0;
  dOffsets[0] = 0;
  dJStarts[0] = 0;
  let traceLen = 1;
  let finalD = 0;
  let finalJ = 0;
  let anyAtEdge = (x0 === midOldLen || x0 === midNewLen) ? 1 : 0;

  if (x0 < midOldLen || x0 < midNewLen) {
    let prevJStart = 0;
    let prevJEnd = 0;
    outer: for (let d = 1; d <= U; d++) {
      const remBudget = U - d;
      let kMin = targetK - remBudget;
      if (kMin < -d) kMin = -d;
      if (((kMin ^ d) & 1) !== 0) kMin++;

      let kMax = targetK + remBudget;
      if (kMax > d) kMax = d;
      if (((kMax ^ d) & 1) !== 0) kMax--;

      const jStart = (d + kMin) >> 1;
      const jEnd = (d + kMax) >> 1;
      const count = jEnd - jStart + 1;
      const prevOff = dOffsets[d - 1];
      const currOff = traceLen;
      dOffsets[d] = currOff;
      dJStarts[d] = jStart;

      const need = currOff + count;
      if (need > trace.length) {
        trace = growTrace(trace, need);
      }
      traceLen = need;

      const prevBase = prevOff - prevJStart;
      const currBase = currOff - jStart;
      const targetCheck = (targetK >= kMin && targetK <= kMax) ? ((d + targetK) >> 1) : -1;

      if (!anyAtEdge && jStart > prevJStart && jEnd <= prevJEnd) {
        let remX = trace[prevBase + jStart - 1];
        let negK = d - (jStart << 1);
        for (let j = jStart; j <= jEnd; j++) {
          const addX = trace[prevBase + j];
          let x = remX >= addX - 1 ? remX + 1 : addX;
          remX = addX;
          let y = x + negK;
          negK -= 2;
          while (oldIds[x] === newIds[y]) {
            x++;
            y++;
          }
          trace[currBase + j] = x;
          if (x === midOldLen || y === midNewLen) anyAtEdge = 1;
        }
        if (targetCheck >= 0 && trace[currBase + targetCheck] === midOldLen) {
          finalD = d;
          finalJ = targetCheck;
          break outer;
        }
      } else {
        for (let j = jStart; j <= jEnd; j++) {
          const k = -d + (j << 1);
          const remX = (j - 1 >= prevJStart && j - 1 <= prevJEnd) ? trace[prevBase + j - 1] : sentinel;
          const addX = (j >= prevJStart && j <= prevJEnd) ? trace[prevBase + j] : sentinel;
          const canRem = remX !== sentinel && remX < midOldLen;
          const canAdd = addX !== sentinel && addX - k - 1 < midNewLen;

          let x;
          if (!canRem) {
            if (!canAdd) {
              trace[currBase + j] = sentinel;
              continue;
            }
            x = addX;
          } else if (!canAdd) {
            x = remX + 1;
          } else {
            x = remX >= addX - 1 ? remX + 1 : addX;
          }

          let y = x - k;
          while (oldIds[x] === newIds[y]) {
            x++;
            y++;
          }
          trace[currBase + j] = x;
          if (x === midOldLen || y === midNewLen) {
            anyAtEdge = 1;
            if (x === midOldLen && y === midNewLen) {
              finalD = d;
              finalJ = j;
              break outer;
            }
          }
        }
      }
      prevJStart = jStart;
      prevJEnd = jEnd;
    }
  }

  return { trace, dOffsets, dJStarts, finalD, finalJ, x0, sentinel };
}

function grow16(trace, need) {
  let cap = trace.length;
  while (cap < need) cap *= 2;
  const next = new Uint16Array(cap);
  next.set(trace);
  sharedTrace16 = next;
  return next;
}

function grow32(trace, need) {
  let cap = trace.length;
  while (cap < need) cap *= 2;
  const next = new Int32Array(cap);
  next.set(trace);
  return next;
}

/** Reconstruct edit runs for the middle segment from the Myers trace. */
function backtrackRuns(res, midOldLen, midNewLen, runsKind, runsCount) {
  const { trace, dOffsets, dJStarts, finalD, finalJ, x0, sentinel } = res;
  const revKind = new Int8Array(finalD * 2 + 2);
  const revCount = new Int32Array(finalD * 2 + 2);
  let rc = 0;
  let d = finalD;
  let j = finalJ;

  while (d > 0) {
    const currX = trace[dOffsets[d] + j - dJStarts[d]];
    const k = -d + (j << 1);
    const pStart = dJStarts[d - 1];
    const pEnd = pStart + (dOffsets[d] - dOffsets[d - 1]) - 1;
    const prevBase = dOffsets[d - 1] - pStart;
    const remX = j - 1 >= pStart ? trace[prevBase + j - 1] : sentinel;
    const addX = (j >= pStart && j <= pEnd) ? trace[prevBase + j] : sentinel;
    const canRem = remX !== sentinel && remX < midOldLen;
    const canAdd = addX !== sentinel && addX - k - 1 < midNewLen;

    let isDel;
    let startX;
    if (!canRem) {
      isDel = false;
      startX = addX;
    } else if (!canAdd || remX >= addX - 1) {
      isDel = true;
      startX = remX + 1;
    } else {
      isDel = false;
      startX = addX;
    }

    const common = currX - startX;
    if (common > 0) {
      if (rc > 0 && revKind[rc - 1] === KEEP) revCount[rc - 1] += common;
      else {
        revKind[rc] = KEEP;
        revCount[rc] = common;
        rc++;
      }
    }
    const op = isDel ? DELETE : INSERT;
    if (rc > 0 && revKind[rc - 1] === op) revCount[rc - 1] += 1;
    else {
      revKind[rc] = op;
      revCount[rc] = 1;
      rc++;
    }
    if (isDel) j--;
    d--;
  }

  if (x0 > 0) {
    if (rc > 0 && revKind[rc - 1] === KEEP) revCount[rc - 1] += x0;
    else {
      revKind[rc] = KEEP;
      revCount[rc] = x0;
      rc++;
    }
  }

  for (let i = rc - 1; i >= 0; i--) {
    runsKind.push(revKind[i]);
    runsCount.push(revCount[i]);
  }
}

/** makefun-diff 1.0.0 compatible patch of { old, new }. */
export function run(input) {
  if (input === null || typeof input !== 'object' || typeof input.old !== 'string' || typeof input.new !== 'string') {
    throw new TypeError('makefun-diff: the input is { old, new }, two strings');
  }

  const oldParts = input.old.split('\n');
  let oldLen = oldParts.length - 1;
  let oldLastBare = false;
  if (oldParts[oldLen] !== '') {
    oldLastBare = true;
    oldLen++;
  }

  const newParts = input.new.split('\n');
  let newLen = newParts.length - 1;
  let newLastBare = false;
  if (newParts[newLen] !== '') {
    newLastBare = true;
    newLen++;
  }

  if (oldLen === 0 && newLen === 0) {
    return `${FORMAT} old=0 new=0 hunks=0 deleted=0 inserted=0\n`;
  }

  const oldNonBare = oldLastBare ? oldLen - 1 : oldLen;
  const newNonBare = newLastBare ? newLen - 1 : newLen;
  const minNonBare = oldNonBare < newNonBare ? oldNonBare : newNonBare;
  let prefix = 0;
  while (prefix < minNonBare && oldParts[prefix] === newParts[prefix]) prefix++;
  if (prefix === minNonBare && oldLastBare && newLastBare && oldLen === newLen && oldParts[prefix] === newParts[prefix]) {
    prefix++;
  }

  if (prefix === oldLen && prefix === newLen) {
    return `${FORMAT} old=${oldLen} new=${newLen} hunks=0 deleted=0 inserted=0\n`;
  }

  let suffix = 0;
  const remOld = oldLen - prefix;
  const remNew = newLen - prefix;
  const minRem = remOld < remNew ? remOld : remNew;
  if (minRem > 0 && oldLastBare === newLastBare && oldParts[oldLen - 1] === newParts[newLen - 1]) {
    suffix = 1;
    while (suffix < minRem && oldParts[oldLen - 1 - suffix] === newParts[newLen - 1 - suffix]) {
      suffix++;
    }
  }

  const midOldLen = oldLen - prefix - suffix;
  const midNewLen = newLen - prefix - suffix;

  const runsKind = [];
  const runsCount = [];
  if (prefix > 0) {
    runsKind.push(KEEP);
    runsCount.push(prefix);
  }

  if (midOldLen === 0) {
    if (midNewLen > 0) {
      runsKind.push(INSERT);
      runsCount.push(midNewLen);
    }
  } else if (midNewLen === 0) {
    runsKind.push(DELETE);
    runsCount.push(midOldLen);
  } else {
    const oldIds = new Int32Array(midOldLen + 1);
    const newIds = new Int32Array(midNewLen + 1);
    oldIds[midOldLen] = -1;
    newIds[midNewLen] = -2;

    const map = new Map();
    let nextId = 1;
    const midOldEnd = oldLen - suffix;
    const midNewEnd = newLen - suffix;
    const oldMidHasBare = suffix === 0 && oldLastBare;
    const newMidHasBare = suffix === 0 && newLastBare;
    const oldNormalEnd = oldMidHasBare ? midOldEnd - 1 : midOldEnd;
    const newNormalEnd = newMidHasBare ? midNewEnd - 1 : midNewEnd;

    let kIdx = 0;
    for (let i = prefix; i < oldNormalEnd; i++) {
      const s = oldParts[i];
      let id = map.get(s);
      if (id === undefined) {
        id = nextId++;
        map.set(s, id);
      }
      oldIds[kIdx++] = id;
    }
    if (oldMidHasBare) oldIds[kIdx++] = 0;

    kIdx = 0;
    for (let i = prefix; i < newNormalEnd; i++) {
      const s = newParts[i];
      let id = map.get(s);
      if (id === undefined) {
        id = nextId++;
        map.set(s, id);
      }
      newIds[kIdx++] = id;
    }
    if (newMidHasBare) {
      newIds[kIdx++] = (oldMidHasBare && oldParts[oldLen - 1] === newParts[newLen - 1]) ? 0 : -3;
    }

    const U = (midOldLen > 64 && midNewLen > 64)
      ? computeUpperBound(oldIds, midOldLen, newIds, midNewLen, nextId)
      : midOldLen + midNewLen;

    const res = midOldLen < U16_SENTINEL
      ? myersForward(oldIds, midOldLen, newIds, midNewLen, U, sharedTrace16, U16_SENTINEL, grow16)
      : myersForward(oldIds, midOldLen, newIds, midNewLen, U, new Int32Array(1 << 20), -1, grow32);

    backtrackRuns(res, midOldLen, midNewLen, runsKind, runsCount);
  }

  if (suffix > 0) {
    runsKind.push(KEEP);
    runsCount.push(suffix);
  }

  const cO = [];
  const cP = [];
  const cDels = [];
  const cIns = [];
  let o = 0;
  let p = 0;
  let deleted = 0;
  let inserted = 0;
  for (let i = 0; i < runsKind.length; i++) {
    const kind = runsKind[i];
    const cnt = runsCount[i];
    if (kind === KEEP) {
      o += cnt;
      p += cnt;
      continue;
    }
    const lastIdx = cO.length - 1;
    if (lastIdx < 0 || cO[lastIdx] + cDels[lastIdx] !== o || cP[lastIdx] + cIns[lastIdx] !== p) {
      cO.push(o);
      cP.push(p);
      cDels.push(kind === DELETE ? cnt : 0);
      cIns.push(kind === INSERT ? cnt : 0);
    } else if (kind === DELETE) {
      cDels[lastIdx] += cnt;
    } else {
      cIns[lastIdx] += cnt;
    }
    if (kind === DELETE) {
      o += cnt;
      deleted += cnt;
    } else {
      p += cnt;
      inserted += cnt;
    }
  }

  const numChanges = cO.length;
  if (numChanges === 0) {
    return `${FORMAT} old=${oldLen} new=${newLen} hunks=0 deleted=0 inserted=0\n`;
  }

  const hunkStarts = [];
  const hunkEnds = [];
  let hStart = 0;
  for (let i = 1; i < numChanges; i++) {
    if (cO[i] - (cO[i - 1] + cDels[i - 1]) > 2 * CONTEXT) {
      hunkStarts.push(hStart);
      hunkEnds.push(i - 1);
      hStart = i;
    }
  }
  hunkStarts.push(hStart);
  hunkEnds.push(numChanges - 1);

  const out = [`${FORMAT} old=${oldLen} new=${newLen} hunks=${hunkStarts.length} deleted=${deleted} inserted=${inserted}\n`];
  for (let h = 0; h < hunkStarts.length; h++) {
    const first = hunkStarts[h];
    const last = hunkEnds[h];
    const oldStart = cO[first] > CONTEXT ? cO[first] - CONTEXT : 0;
    const newStart = cP[first] - (cO[first] - oldStart);
    const remAfter = oldLen - (cO[last] + cDels[last]);
    const after = remAfter < CONTEXT ? remAfter : CONTEXT;
    const oldEnd = cO[last] + cDels[last] + after;
    const newEnd = cP[last] + cIns[last] + after;
    out.push(`@ ${oldStart + 1} ${oldEnd - oldStart} ${newStart + 1} ${newEnd - newStart}\n`);

    let at = oldStart;
    for (let ci = first; ci <= last; ci++) {
      const co = cO[ci];
      for (; at < co; at++) {
        out.push(at === oldLen - 1 && oldLastBare ? `=${oldParts[at]}\n%\n` : `=${oldParts[at]}\n`);
      }
      const dels = cDels[ci];
      for (let i = 0; i < dels; i++) {
        const idx = co + i;
        out.push(idx === oldLen - 1 && oldLastBare ? `-${oldParts[idx]}\n%\n` : `-${oldParts[idx]}\n`);
      }
      const cp = cP[ci];
      const ins = cIns[ci];
      for (let i = 0; i < ins; i++) {
        const idx = cp + i;
        out.push(idx === newLen - 1 && newLastBare ? `+${newParts[idx]}\n%\n` : `+${newParts[idx]}\n`);
      }
      at = co + dels;
    }
    for (; at < oldEnd; at++) {
      out.push(at === oldLen - 1 && oldLastBare ? `=${oldParts[at]}\n%\n` : `=${oldParts[at]}\n`);
    }
  }

  return out.join('');
}
