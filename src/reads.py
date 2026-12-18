from src.sequence import DNASequence
import gzip

class SequencingRead(DNASequence):
    def __init__(self, id, sequence, quality):
        super().__init__(id, sequence)
    
        if not quality:
            raise ValueError("Quality string is empty")

        if len(quality) != self.sequence_length:
            raise ValueError("Length of quality and sequence should be the same")

        self.quality = quality

def parse_fastq(fastq_file):
    """Yields individual sequencing reads from a FASTQ file"""

    # checking for compressed or uncompressed
    if str(fastq_file).endswith(".gz"):
        open_file = gzip.open
    else:
        open_file = open
    
    with open_file(fastq_file, "rt") as infile:
        while True:
            id = infile.readline()
            if id == "":
                break

            if not id.startswith("@"):
                raise ValueError(f"Identifier {id} is incorrectly formatted")
            id = id.rstrip("\n")[1:]

            sequence = infile.readline()
            if not sequence:
                raise ValueError(f"Incomplete read for {id}")
            sequence = sequence.rstrip("\n")
            
            separator = infile.readline()
            if not separator:
                raise ValueError(f"Incomplete read for {id}")
            if not separator.startswith("+"):
                raise ValueError(f"{id}'s separator is not correctly formatted")
            separator = separator.rstrip("\n")

            quality = infile.readline()
            if not quality:
                raise ValueError(f"Incomplete read for {id}")
            quality = quality.rstrip("\n")

            yield SequencingRead(id, sequence, quality)
