//
//  WebPredotar.java
//
import java.util.*;
import java.io.*;
import java.text.*;
import javax.servlet.http.*;
import javax.servlet.*;

public class WebPredotar extends HttpServlet {

    Predictor[] sp_predictors;
    Predictor[] cp_predictors;
    Predictor[] mit_predictors;

    SequenceFormat[] formats;
        
    public static int PLANT = 0;
    public static int ANIMAL = 1;
    public static int prediction_mode = PLANT;

    DecimalFormat formatter = new DecimalFormat("0.00");

    public WebPredotar() {
        try {
											
            sp_predictors = new SpPredictor[10];
            for (int i=0; i < 10; i++) {
                if (prediction_mode == PLANT)
                    sp_predictors[i] = new SpPredictor("sp_bnet" + i);
                else
                    sp_predictors[i] = new SpPredictor("animal_sp_bnet" + i);
			}
			
			if (prediction_mode == PLANT) {
                cp_predictors = new CpPredictor[10];
                for (int i=0; i < 10; i++) {
                    cp_predictors[i] = new CpPredictor("cp_bnet" + i);
                }
            }
			
			mit_predictors = new MtPredictor[10];
			for (int i=0; i < 10; i++) {
                            if (prediction_mode == PLANT)
                                mit_predictors[i] = new MtPredictor("mit_bnet" + i);
                            else
				mit_predictors[i] = new MtPredictor("animal_mt_bnet" + i);
			}
						
			System.out.println("initializing sequence formats...");
									
			formats = new SequenceFormat[4];
			
			formats[0] = new FastaFormat();
			formats[1] = new GenbankFormat();
                        formats[2] = new EMBLFormat();
			formats[3] = new RawFormat();
                }
		catch (Exception e) {
			System.out.println(e.toString());
		}
    }
    
    public void doGet(HttpServletRequest request,
                      HttpServletResponse response)
        throws IOException, ServletException
    {
    
    	response.setContentType("text/html");
    	
    	PrintWriter out = response.getWriter();
    	
    	out.println ("<!DOCTYPE HTML PUBLIC \"-//W3C//DTD HTML 4.0//EN\" \"http://www.w3.org/TR/REC-html40/strict.dtd\">");
    	out.println("<html>");
        
        out.println("<head>");

        out.println("<title>Predotar prediction</title>");
        out.println("<LINK REL=StyleSheet HREF=\"predotar.css\" TYPE=\"text/css\">");
        out.println("</head>");
        out.println("<body>");
        
        out.println("<TABLE WIDTH=\"100%\"><TR><TD><IMG SRC=\"predotar.jpg\" ALT=\"predotar logo\" WIDTH=\"217\" HEIGHT=\"113\"></TD>");
		out.println("<TH>A prediction service for identifying putative mitochondrial, plastid and ER targeting sequences</TH></TR></TABLE>");
                
        out.print("<HR><P>Predotar v. 1.03 ");
                
        if (request.getParameter("plastids").equals("0")) {
            prediction_mode = ANIMAL;
            out.print("Not ");
        }
        else {
            prediction_mode = PLANT;
        }
        out.println("using plastid prediction networks</P>");
        out.println("<HR><TABLE WIDTH=\"100%\">");
        out.print("<TR STYLE=\"background: yellow\"><TH>Sequence</TH><TH>Mitochondrial</TH>");
        if (prediction_mode == PLANT)
            out.print("<TH>Plastid</TH>");
        out.println("<TH>ER</TH><TH>Elsewhere</TH><TH>Prediction</TH></TR>");
        
        readSequences(request.getParameter("name"), request.getParameter("sequence"), out);		
		
        out.println("</TABLE>");
        out.println("<P>Questions or suggestions about Predotar or the website should be addressed to <A HREF=\"mailto:small@evry.inra.fr\">Ian Small</A></P>");
        out.println("<P>We suggest you read this short text on <A HREF=\"interpretation.html\">interpreting the results from Predotar</A></P>");
        out.println("</body>");
        out.println("</html>");
        out.close();
    }

    public void doPost(HttpServletRequest request,
                      HttpServletResponse response)
        throws IOException, ServletException
    {
        doGet(request, response);
    }
    
    
    public void readSequences(String name, String sequences, PrintWriter writer) {
    
        Sequence seq = null;
        int seqcount = 0;
        
        try {
                        
            //read contents of file
            BufferedReader reader = new BufferedReader(new StringReader(sequences), 65536);	// 64K buffer
                                    
            reader.mark(32000);
            
            for (int i=0; i< formats.length; i++) {
            
                if ( formats[i].isMyFormat(reader) ) {
            
                    reader.reset();
                    int prediction_count = 0;

                    while ( (seq = formats[i].readNextSequence(reader)) != null ) {
                        seqcount++;
                        if (seq.name.equals("unknown sequence") && name != null) {
                            if (name.length() > 0)
                                seq.name = name;
                        }
                        writer.println("<TR><TD>" + seq.name + "</TD>");

                        if (seq.sequence.startsWith("M")) {
                            if (predictSequence(seq, writer))
                                    prediction_count++;
                        }
                        else
                                writer.println("<TD COLSPAN=3>Discarding " + seq.name + ": no terminal Met</TD></TR>");
                    }
                    reader.close();	
                    return;
                }
                reader.reset();	//rewind reader between format tests
                    
            }
            
        }
        catch (Exception e) {
                e.printStackTrace();
        }

	}
    
    private boolean predictSequence(Sequence seq, PrintWriter writer) {
		
        double mit_prediction = 0.0;
        double sp_prediction = 0.0;
        double cp_prediction = 0.0;
        double no_prediction = 0.0;
		double predictionSum = 0.0;
			
		try {
		
			for (int i=0; i<mit_predictors.length; i++) {	
				mit_prediction = mit_predictors[i].predict(seq);
				predictionSum += mit_prediction;
			}

                        mit_prediction = predictionSum/mit_predictors.length;
                        
                        //convert to probability
                        mit_prediction = MtPredictor.predictionToProbability(mit_prediction);
			writer.write("<TD>" + formatter.format(mit_prediction) + "</TD>");
			
			if (prediction_mode == PLANT){
                            predictionSum = 0.0;
                            for (int i=0; i<cp_predictors.length; i++) {	
                                    cp_prediction = cp_predictors[i].predict(seq);
                                    predictionSum += cp_prediction;
                            }
                            
                            cp_prediction = predictionSum/cp_predictors.length;
                            
                            //convert to probability
                            cp_prediction = CpPredictor.predictionToProbability(cp_prediction);
                            writer.write("<TD>" + formatter.format(cp_prediction) + "</TD>");
                        }
			
			predictionSum = 0.0;
			                        
                        for (int i=0; i<sp_predictors.length; i++) {	
				sp_prediction = sp_predictors[i].predict(seq);
				predictionSum += sp_prediction;
			}

			sp_prediction = predictionSum/sp_predictors.length;
                        
                        //convert to probability
                        sp_prediction = SpPredictor.predictionToProbability(sp_prediction);
			writer.write("<TD>" + formatter.format(sp_prediction) + "</TD>");
                        
                        no_prediction = (1-sp_prediction)*(1-mit_prediction)*(1-cp_prediction);
                        writer.write("<TD>" + formatter.format(no_prediction) + "</TD>");
                        
                        //write textual prediction
                        if (mit_prediction > cp_prediction && mit_prediction > sp_prediction) {
                            if (mit_prediction > no_prediction)
                                writer.write("<TD>mitochondrial");
                            else if (mit_prediction >= 0.2)
                                writer.write("<TD>possibly mitochondrial");
                            else
                                writer.write("<TD>none");
                        }
                        else if (cp_prediction > mit_prediction && cp_prediction > sp_prediction) {
                            if (cp_prediction > no_prediction)
                                writer.write("<TD>plastid");
                            else if (cp_prediction >= 0.2)
                                writer.write("<TD>possibly plastid");
                            else
                                writer.write("<TD>none");
                        }
                        else if (sp_prediction > mit_prediction && sp_prediction > cp_prediction) {
                            if (sp_prediction > no_prediction)
                                writer.write("<TD>ER");
                            else if (sp_prediction >= 0.2)
                                writer.write("<TD>possibly ER");
                            else
                                writer.write("<TD>none");
                        }
                        else
                            writer.write("<TD>none");

                        writer.println("</TD></TR>");

			return true;	//did prediction
		}
		catch (InvalidSequenceException seq_err) {
		
			System.out.println("Prediction abandoned for " + seq_err.seq.name);
			System.out.println(seq_err.seq.sequence);
			System.out.println(seq_err.getMessage());
			System.out.println();
			return false; //no prediction
		}
	}
			
}
