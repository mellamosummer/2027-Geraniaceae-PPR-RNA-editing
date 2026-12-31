
import java.io.*;
import java.util.*;

public class CpPredictor extends Predictor {

        public CpPredictor(String filename) throws IOException {
        
            super(filename);
        
        }

	public void numerize(Sequence seq) throws InvalidSequenceException{
	
		//subclasses must load input layer with appropriate values
                //and throw Exception if sequence cannot be numerized
	
		//based on c-2-21-1 h-2-21-1 n-2-20-1 n-21-60-1
                
                if (seq.length() < 60)
                    throw new InvalidSequenceException(seq,seq.name + " is too short");
		
		for (int i=1; i < 21; i++) {
			inputs[i-1].activation = seq.netCharge(i,1);	
		}
		for (int i=1; i < 21; i++) {
			inputs[i+19].activation = seq.netHydrophobicity(i,1);	
		}
		double[] comp = seq.composition(2,20);
		for (int i=0; i < 20; i++) {
			inputs[i+40].activation = comp[i];	
		}
                comp = seq.composition(21,60);
		for (int i=0; i < 20; i++) {
			inputs[i+60].activation = comp[i];	
		}

	}
        
        public static double predictionToProbability(double prediction) {
        
            return Math.min(Math.max(-5.7568*Math.pow(prediction,5.0)+13.87*Math.pow(prediction,4.0)-11.47*Math.pow(prediction,3.0)+3.8623*Math.pow(prediction,2.0)+0.4921*prediction+0.0006,0.0),1.0);
        
        }
	
}
