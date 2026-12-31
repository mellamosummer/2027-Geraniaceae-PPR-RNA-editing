import java.io.*;

public class EMBLFormat implements SequenceFormat {

	public String getFormat() {
			
		return "EMBL/Swissprot";
		
	}
	
	public boolean isMyFormat(BufferedReader reader) throws IOException{
	
		String s;
				
		do {
			s=reader.readLine();
			if (s == null)
				return false;
		} while (s.trim().equals(""));

		
		if (s.startsWith("ID   "))
			return true;
			
		return false;
		
	}
		
	
	public Sequence readNextSequence(BufferedReader reader) throws IOException {
	
		String s;
		
		while (true) {
		
			s=reader.readLine();
			
			if (s==null)	//end of file
				return null;
			else {
				if (s.trim().startsWith("ID   "))
					break;
			}
		}
		
		Sequence seq = new Sequence();
		
		seq.name = s.substring(5);
		
		do {
		
			s=reader.readLine();
			
			if (s.trim().startsWith("DE   "))
				seq.description = s.substring(5);
				
		}while (!s.startsWith("SQ   "));
		
		if (seq.description == null)
			seq.description = "no description";
			
		int c;
		char ch;
		
		while ( (c=reader.read()) != -1) {
		
			ch = (char) c;
			
			if (Character.isLetter(ch))
				seq.append(Character.toUpperCase(ch));
			else if (ch == '/')	//end of sequence
				break;
				
		}
		
		seq.fixSequence();
		return seq;
		
	}

	
}
