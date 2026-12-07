import pdb
import sys
import heapq
from functools import total_ordering
import numpy as np
import matplotlib.pyplot as plt

# Priority queue
#i################################################################################
@total_ordering
class PQ_item:
    def __init__(self, ple_l, ple_r, key):
        self.m_ple_l = ple_l
        self.m_ple_r = ple_r
        self.m_value = key

    def __repr__(self):
        return f"Item(value={self.m_value})"


    def __eq__(self, other):
        if isinstance(other, PQ_item):
            return self.m_value == other.m_value
        return NotImplemented

    def __lt__(self, other):
        if isinstance(other, PQ_item):
            return self.m_value < other.m_value
        return NotImplemented

    def get_ple_l(self):
        return self.m_ple_l
    def get_ple_r(self):
        return self.m_ple_r
    def get_value(self):
        return self.m_value

# Custom comparator to store items in a max-heap
class Priority_queue:
    def __init__(self):
        self._queue = []

    def push(self, item):
        # Push with negative value to simulate max-heap
        # heapq.heappush(self._queue, (-item.m_value, item))
        heapq.heappush(self._queue, item)

    def pop(self):
        # Pop and return the item (ignoring the negative value)
        return heapq.heappop(self._queue)# [1]

    def peek(self):
        # Peek at the highest value item without popping
        return self._queue[0] if self._queue else None # was [0][1]

    def is_empty(self):
        return len(self._queue) == 0

    def size(self):
        return len(self._queue)

# Polyline encoding
#i################################################################################
class PL_encoding:
    def __init__(self, index, value, status):
        self.m_index = index
        self.m_value = value
        self.m_status = status

    def get_index(self):
        return self.m_index
    def get_status(self):
        return self.m_status
    def get_value(self):
        return self.m_value
    def pretty_print(self):
        msg = "PLE %d %.2f %s" % (self.m_index, self.m_value, self.m_status)
        return msg
    def pp(self):
        return self.pretty_print()

# Main class
#i################################################################################
class PL_simplify_np:
    def __init__(self, xvalues, yvalues, threshold, verbose_level=0, view=False):
        self.m_xvalues = xvalues
        self.m_yvalues  = yvalues
        self.m_t = threshold
        self.m_verbose_level = verbose_level
        self.m_view = view

        self.m_N = len(self.m_yvalues)
        self.m_active = []

        self.encode()

    def plateaus_internal(self, values):
        # Iterate through the list and find ranges of consecutive equal values
        ranges = []

        start = 1  # Initialize the start index of a range # xfc: index 0 taken care of with 'B'
        while start < len(values) - 1:
            # Check for consecutive equal values: look ahead
            end = start
            while end < len(values) - 1 and values[end] == values[end + 1]:
                end += 1

            # Two conditions:
            # 1. If there are at least two consecutive equal values, store the range
            # 2. If we end witha plateau: do not record it, since E is stored anyway
            if end > start and end<self.m_N-1:

                ranges.append((start, end))
                # flat bottom
                if values[start] < values[start-1] and values[end] < values[end+1]:
                    ple = PL_encoding(start, values[start], 'm')
                    self.m_active.append(ple)
                # flat top
                elif values[start] > values[start-1] and values[end] > values[end+1]:
                    ple = PL_encoding(start, values[start], 'M')
                    self.m_active.append(ple)
            # Only one point: end==start
            else:
                # comparing to neighbors requires 2 neighbors
                if start>0:
                    if values[start]<values[start-1] and values[start]< values[start+1]:
                        ple = PL_encoding(start, values[start], 'm')
                        self.m_active.append(ple)
                    elif values[start]>values[start-1] and values[start] > values[start+1]:
                        ple = PL_encoding(start, values[start], 'M')
                        self.m_active.append(ple)


            # Move start to the next position after the current range
            start = end + 1
        return ranges

    def encode(self):

        # add first, index 0
        self.m_active.append( PL_encoding(0, self.m_yvalues[0], 'B') )
        # process 1 to N-2
        self.plateaus_internal(self.m_yvalues)
        # add last, index N-1
        self.m_active.append( PL_encoding(self.m_N-1, self.m_yvalues[0], 'E') )

        #code = [self.m_active[i].pp() for i in range(0, len(self.m_active))]
        code = [self.m_active[i].pp() for i in range(0, len(self.m_active))]
        #code = ''.join([self.m_active[i].get_status() for i in range(0, len(self.m_active))])
        if self.m_verbose_level>=3:
            print("Seq encoding:", code)

    def active_pair_diff(self, i, j):
        return self.m_active[i].get_value() - self.m_active[j].get_value()

    # one pass on active to find the best pair
    def init_pairs_in_active(self):
        pq = Priority_queue()

        for i in range(1, len((self.m_active))-1):
            # cancel a min with the neighboring M
            if self.m_active[i].get_status() != 'm':
                continue

            ple_l = self.m_active[i-1]
            ple_i = self.m_active[i]
            ple_r = self.m_active[i+1]

            # for each m, find the best pair
            assert(ple_l.get_status() == 'M' or ple_l.get_status() == 'B')
            assert(ple_r.get_status() == 'M' or ple_r.get_status() == 'E')

            diff_l = self.active_pair_diff(i-1, i); assert(diff_l >= 0)
            diff_r = self.active_pair_diff(i+1, i); assert(diff_r >= 0)

            if diff_l<diff_r and diff_l < self.m_t:
                pq.push( PQ_item(ple_l, ple_i, diff_l) )
            elif diff_r < self.m_t:
                pq.push( PQ_item(ple_i, ple_r, diff_r) )
        if self.m_verbose_level>=3:
            print("PQ size: ", pq.size())
        return pq

    # one pass on active to find the best pair
    def _simplify(self, pq):

        cancelled = set()
        pq_is = pq.size() # init size
        while not pq.is_empty() and pq.peek().get_value() < self.m_t:
            item = pq.pop()
            # msg = "Popped item with value %.2f" % item.get_value(); print(msg)

            ple_l = item.get_ple_l()
            ple_r = item.get_ple_r()
            # pair stil alive: cancel endpoints
            if (not ple_l in cancelled) and (not ple_r in cancelled):
                cancelled.add(ple_l)
                cancelled.add(ple_r)

        # PQ itertions over: let us count
        alive = set(self.m_active)  - cancelled
        alive_sorted = sorted(alive, key = lambda x: x.m_index)
        assert(len(cancelled)+len(alive) == len(self.m_active))

        msg = [r.pp() for r in alive_sorted]; # print(msg)
        if self.m_verbose_level>=3:
            msg = "Simplif iteration completed, stats on nodes: all dead alive: %d %d %d" % \
                (len(self.m_active), len(cancelled), len(alive));
            print(msg)

        self.m_active = alive_sorted

    # simplify, and return the indices of the persistent local extrema
    def simplify(self, ofname=None):
        i = 0
        while True:
            pq = self.init_pairs_in_active()
            if pq.size() == 0:
                if self.m_verbose_level>=3:
                    print("No pair to cancel")
                break
            msg  = "\n=== Simplif iteration %d with %d pairs i.e. %d nodes" % (i, pq.size(), 2*pq.size())
            if self.m_verbose_level>=3:
                print(msg);
            i += 1
            self._simplify(pq)

        peaks = [r.m_index for r in self.m_active]
        if self.m_verbose_level>=3:
            print(peaks, len(peaks))

        # plt.plot(range(0, self.m_N), self.m_yvalues, marker='o', linestyle='-', color='b')#, label="Polyline")
        # plt.plot(range(0, self.m_N), self.m_yvalues, linestyle='-', color='b')#, label="Polyline")

        #xx = np.arange(0, self.m_N)
        fig, ax1 = plt.subplots()
        ax1.plot(self.m_xvalues, self.m_yvalues, color='blue')# , label='Polyline (x, y)')
        #x_peaks = xx[peaks]
        x_peaks = self.m_xvalues[peaks]
        y_peaks = np.array(self.m_yvalues)[peaks]
        ax1.scatter(x_peaks, y_peaks, color='red') #, label="Local Maxima")

        if self.m_view:
            plt.show()
        if ofname is not None:
            plt.savefig(ofname)
            print("Dumped ", ofname)
        plt.close()
        return peaks
